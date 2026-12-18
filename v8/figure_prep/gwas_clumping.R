library(data.table)

# FinnGen-style dynamic LD clumping. Sources:
# https://doi.org/10.1038/s41586-022-05473-8
# https://github.com/FINNGEN/autoreporting (--dynamic-r2-chisq)
# Uses lead-specific r2 = chisq_constant / qchisq(P, df=1, lower.tail=FALSE).
# No fixed-r2 cap and no additional distance-only pruning.

clump_log_p <- function(p, zero_floor = NULL) {
  raw <- as.character(p)
  mantissa <- suppressWarnings(as.numeric(sub('[eE].*$', '', raw)))
  exponent <- ifelse(grepl('[eE]', raw), suppressWarnings(as.numeric(sub('^.*[eE]', '', raw))), 0)
  if (any(!is.finite(mantissa) | !is.finite(exponent) | mantissa < 0)) stop('Invalid P values.')
  floored <- mantissa == 0
  if (any(floored)) {
    if (is.null(zero_floor) || !is.finite(zero_floor) || zero_floor <= 0 || zero_floor >= 1) {
      stop('P=0 has lost its significance magnitude. Supply nonzero P strings (e.g. 1e-500), or explicitly choose --dynamic-zero-p-floor for an approximate analysis.')
    }
    mantissa[floored] <- zero_floor
    exponent[floored] <- 0
    warning(sprintf('Approximating %d rounded-zero P values with %g.', sum(floored), zero_floor))
  }
  result <- log(mantissa) + exponent * log(10)
  if (any(result > 0)) stop('P must not exceed 1.')
  list(log_p = result, floored = floored)
}

dynamic_clump <- function(variants, edges, chisq_constant = 5, kb = 500, p1 = 5e-8) {
  if (!is.finite(chisq_constant) || chisq_constant <= 0 || !is.finite(kb) || kb <= 0 ||
      !is.finite(p1) || p1 <= 0 || p1 >= 1) stop('Invalid dynamic-clumping parameters.')
  v <- data.table::copy(variants)
  if (anyDuplicated(v$SNP)) stop('Duplicate SNP IDs.')
  if (any(!is.finite(v$log_p) | v$log_p > 0) || any(!is.finite(v$BP) | v$BP <= 0)) stop('Invalid association coordinates or log P.')
  data.table::setorder(v, log_p, CHR, BP, SNP)
  v[, CHISQ := stats::qchisq(log_p, df = 1, lower.tail = FALSE, log.p = TRUE)]
  v[, R2_THRESHOLD := chisq_constant / CHISQ]
  n <- nrow(v)
  e <- data.table::copy(edges)
  if (nrow(e)) {
    if (any(!is.finite(e$R2) | e$R2 < 0 | e$R2 > 1)) stop('Invalid/undefined LD values.')
    a <- match(e$SNP_A, v$SNP); b <- match(e$SNP_B, v$SNP)
    if (anyNA(a) || anyNA(b)) stop('LD contains SNPs outside association candidates.')
    e[, `:=`(source = pmin(a, b), target = pmax(a, b))]
    e <- e[source != target & v$CHR[source] == v$CHR[target] &
             abs(v$BP[source] - v$BP[target]) <= kb * 1000 &
             R2 >= v$R2_THRESHOLD[source]]
  } else e[, `:=`(source = integer(), target = integer())]
  # Only earlier (stronger) variants can absorb later variants. Sparse adjacency
  # avoids an O(number_of_leads * number_of_edges) repeated LD scan.
  adjacency <- split(seq_len(nrow(e)), e$source)
  assigned <- rep(NA_integer_, n); lead_r2 <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    if (!is.na(assigned[i]) || v$log_p[i] > log(p1)) next
    assigned[i] <- i; lead_r2[i] <- 1
    rows <- adjacency[[as.character(i)]]
    rows <- rows[is.na(assigned[e$target[rows]])]
    if (length(rows)) {
      assigned[e$target[rows]] <- i
      lead_r2[e$target[rows]] <- e$R2[rows]
    }
  }
  v[, `:=`(lead_SNP = SNP[assigned], lead_r2 = lead_r2,
            status = ifelse(is.na(assigned), 'unassigned', ifelse(assigned == seq_len(n), 'lead', 'clumped')))]
  v
}

run_dynamic_worker <- function(args) {
  # Positional arguments are supplied by gwas_clumping.py, not a cloud reader.
  if (length(args) != 8L) stop('Worker needs: assoc bfile out chisq kb p1 p2 zero_p_floor_or_none')
  assoc <- args[1]; bfile <- args[2]; out <- args[3]
  constant <- as.numeric(args[4]); kb <- as.numeric(args[5])
  p1 <- as.numeric(args[6]); p2 <- as.numeric(args[7])
  floor_p <- if (args[8] == 'none') NULL else as.numeric(args[8])
  if (!is.finite(p1) || p1 <= 0 || !is.finite(p2) || p2 < p1 || p2 >= 1 ||
      !is.finite(constant) || constant <= 0 || !is.finite(kb) || kb <= 0) stop('Require 0 < p1 <= p2 < 1 and positive chi-square constant / kb.')
  v <- data.table::fread(assoc, colClasses = c(SNP = 'character', P = 'character'))
  if (!all(c('SNP','P') %in% names(v))) stop('Association file must contain SNP and P.')
  numeric_p <- suppressWarnings(as.numeric(v$P))
  if (any(!is.finite(numeric_p) | numeric_p < 0 | numeric_p > 1)) stop('Invalid P values.')
  v <- v[numeric_p <= p2, .(SNP, P)]
  lp <- clump_log_p(v$P, floor_p)
  v[, `:=`(log_p = lp$log_p, P_FLOORED = lp$floored)]
  if (!is.null(floor_p) && floor_p > p1) stop('Zero-P approximation must be <= p1.')
  if (anyDuplicated(v$SNP)) stop('Duplicate association SNP IDs.')
  bim <- data.table::fread(paste0(bfile, '.bim'), header = FALSE, select = c(1,2,4),
                          col.names = c('CHR','SNP','BP'), colClasses = c(V1='character',V2='character'))
  bim <- bim[SNP %in% v$SNP]
  if (anyDuplicated(bim$SNP) || nrow(bim) != nrow(v)) stop('Candidate SNPs missing from or duplicated in LD panel.')
  v <- merge(v, bim, by = 'SNP', sort = FALSE)
  empty_edges <- data.table::data.table(SNP_A=character(), SNP_B=character(), R2=numeric())
  edges <- empty_edges
  if (nrow(v) > 1L && any(v$log_p <= log(p1))) {
    data.table::fwrite(v[, .(SNP)], paste0(out, '.extract'), col.names=FALSE)
    run_plink <- function(arguments) {
      status <- system2('plink', arguments)
      if (status != 0L) stop('PLINK failed; see worker logs.')
    }
    subset <- paste0(out, '.subset')
    run_plink(c('--bfile', shQuote(bfile), '--extract', shQuote(paste0(out,'.extract')),
                '--make-bed', '--freq', '--out', shQuote(subset)))
    freq <- data.table::fread(paste0(subset,'.frq'))
    if (any(!is.finite(freq$MAF) | freq$MAF <= 0)) stop('Undefined/monomorphic LD-panel candidate; resolve before clumping.')
    threshold <- min(constant / stats::qchisq(v$log_p[v$log_p <= log(p1)],
                          df=1, lower.tail=FALSE, log.p=TRUE))
    # The dprime modifier requests haplotype-based r2, as used by PLINK 1.9 clumping.
    # A single sparse LD pass replaces repeated PLINK invocations for every lead.
    run_plink(c('--bfile', shQuote(subset), '--r2', 'gz', 'dprime',
                '--ld-window', '999999999', '--ld-window-kb', as.character(kb),
                '--ld-window-r2', format(max(0, min(1, threshold) - 1e-10), scientific=TRUE),
                '--out', shQuote(out)))
    edges <- data.table::fread(cmd=paste('gzip -dc', shQuote(paste0(out,'.ld.gz'))),
                               select=c('SNP_A','SNP_B','R2'))
  }
  result <- dynamic_clump(v, edges, constant, kb, p1)
  leads <- result[status == 'lead', .(CHR, F=1L, SNP, BP, P, CHISQ, R2_THRESHOLD, P_FLOORED)]
  members <- result[status == 'clumped', .(TOTAL=.N, SP2=paste(SNP, collapse=',')), by=lead_SNP]
  leads <- merge(leads, members, by.x='SNP', by.y='lead_SNP', all.x=TRUE, sort=FALSE)
  leads[is.na(TOTAL), `:=`(TOTAL=0L, SP2='NONE')]
  # TOTAL/SP2 describe assigned candidates up to p2, not PLINK's nonsignificant bins.
  data.table::fwrite(leads, paste0(out,'.clumped'), sep='\t')
  data.table::fwrite(result, paste0(out,'.assignments.tsv'), sep='\t')
  data.table::fwrite(data.table::data.table(chisq_constant=constant, kb=kb, p1=p1, p2=p2,
    zero_p_floor=if(is.null(floor_p)) NA_real_ else floor_p, approximated_zero_p=sum(v$P_FLOORED),
    candidates=nrow(v), leads=nrow(leads), ld_estimator='PLINK1.9 haplotype r2'),
    paste0(out,'.settings.tsv'), sep='\t')
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args) && args[1] == "--dynamic-worker") {
  run_dynamic_worker(args[-1])
} else {

prefix <- if (length(args) >= 1L) args[1] else "gs://aou_wlu/v8_analysis/clumped_results"
pops <- c("AFR","AMR","EAS","EUR", "MID", "SAS", "META")  # <-- edit to your set

parse_meta <- function(uri) {
  relative <- substring(uri, nchar(sub("/+$", "", prefix)) + 2L)
  pop <- strsplit(relative, "/", fixed=TRUE)[[1]][1]
  base <- basename(uri)
  chrom <- sub("^.*_chr([0-9]+|X|Y|M)\\.clumped$", "\\1", base)
  pheno <- sub(paste0("^", pop, "_(.*)_chr([0-9]+|X|Y|M)\\.clumped$"), "\\1", base)
  list(POP = pop, PHENO = pheno, CHROM = paste0("chr", chrom))
}

read_one <- function(uri, i, n) {
  message(sprintf("  [%d/%d] Reading %s", i, n, basename(uri)))
  meta <- parse_meta(uri)
  dt <- fread(sprintf("gcloud storage cat %s", shQuote(uri)))
  dt[, `:=`(ancestry = meta$POP, Phenotype = meta$PHENO, chromosome = meta$CHROM)]
  setcolorder(dt, c("ancestry","Phenotype","chromosome",
                    setdiff(names(dt), c("ancestry","Phenotype","chromosome"))))
  dt
}

all <- list()

for (pop in pops) {
  message(sprintf("Listing files for POP = %s ...", pop))
  uris <- system(
    sprintf("gcloud storage ls %s/%s/results/phenotype_*/*.clumped", prefix, pop),
    intern = TRUE
  )

  if (!length(uris)) {
    message(sprintf("  No files found for %s", pop))
    next
  }

  message(sprintf("  Found %d files for %s", length(uris), pop))

  all[[pop]] <- rbindlist(
    lapply(seq_along(uris), function(i) read_one(uris[i], i, length(uris))),
    fill = TRUE
  )
}

dt <- rbindlist(all, fill = TRUE)
output <- if (length(args) >= 2L) args[2] else "~/Desktop/all_clumped_annotated.tsv"
fwrite(dt, path.expand(output), sep = "\t")

}
