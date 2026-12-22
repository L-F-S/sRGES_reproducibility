# Resamples the authors' own tie-breaking, in their own code, on the signatures
# an independent implementation fails to reproduce.
#
# tie_failure_attainability.py answers the same question with a reimplementation
# of rank(-1 * z, ties.method = "random"). This script answers it with
# cmap_score_new itself: for each signature we fail on, it draws N_STATES
# independent rankings and counts how often the score equals the published value
# and how often it equals ours. A published value returned by every draw would be
# forced by the inputs; one returned by some draws only is a draw like any other.
#
# Restricted to the failing signatures (a few thousand per cancer rather than
# 66 510), so many states cost minutes rather than hours.
#
# Inputs : <bundle>/raw/lincs/lincs_signatures_cmpd_landmark.RData,
#          <bundle>/<cancer>/<cancer>_sig.csv,
#          <netcos_out>/rges_binchen_inputs_<cancer>.tsv (the failing ids, the
#          published score and ours), and cmap_score_new from core_functions.R.
# Outputs: other_outputs/tie_failure_attainability_R_<cancer>.tsv, one row per
#          failing signature; no input is written to.
#
# Usage  : Rscript src/rerun_binchen_rges_attainability.R
#
# Paths are literal because this sources third-party R and cannot import
# conf.py; `bundle` mirrors conf.BC_DISEASE_DATA and `netcos_out`
# conf.BINCHEN_VALIDATION_OUT_DIR.

bundle <- "/home/signorini/data/BinChen2017/data/data"
src <- "/home/signorini/binchen_review/sources/chen2017_code/RGES_paper_code_2017"
netcos_out <- "/home/signorini/netcos/other_outputs/validations/binchen2017"
out_dir <- "/home/signorini/binchen_review/other_outputs"

source(textConnection(paste(readLines(file.path(src, "core_functions.R"))[1:77],
                            collapse = "\n")))
load(file.path(bundle, "raw", "lincs", "lincs_signatures_cmpd_landmark.RData"))
gene.list <- rownames(lincs_signatures)

N_STATES <- 100
TOL <- 1e-12

for (cancer in c("LIHC", "BRCA", "COAD")) {
  sig <- read.csv(file.path(bundle, cancer, paste0(cancer, "_sig.csv")))
  dzs <- subset(sig, !is.na(landmark))
  dz_genes_up   <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange > 0]))
  dz_genes_down <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange < 0]))

  ours <- read.delim(file.path(netcos_out,
                               paste0("rges_binchen_inputs_", cancer, ".tsv")),
                     colClasses = c(id = "character"))
  failing <- ours[abs(ours$difference) > TOL, ]
  ids <- failing$id
  published <- failing$RGES_binchen
  mine <- failing$RGES_ours

  n_pub <- integer(length(ids))
  n_mine <- integer(length(ids))
  values <- vector("list", length(ids))
  t0 <- Sys.time()
  for (state in seq_len(N_STATES)) {
    set.seed(1000 + state)
    scores <- vapply(ids, function(sid) {
      ces <- data.frame(gene.list,
                        rank(-1 * lincs_signatures[, sid], ties.method = "random"))
      colnames(ces) <- c("ids", "rank")
      cmap_score_new(dz_genes_up, dz_genes_down, ces)
    }, FUN.VALUE = numeric(1))
    n_pub <- n_pub + as.integer(abs(scores - published) <= TOL)
    n_mine <- n_mine + as.integer(abs(scores - mine) <= TOL)
    for (k in seq_along(ids)) {
      values[[k]] <- c(values[[k]], round(scores[k], 12))
    }
  }
  cat(sprintf("%s: %d signatures x %d states, %.1f min\n", cancer, length(ids),
              N_STATES, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  out <- data.frame(id = ids, published = published, ours = mine,
                    n_states = N_STATES,
                    n_states_equal_published = n_pub,
                    n_states_equal_ours = n_mine,
                    n_distinct_values = vapply(values,
                                               function(v) length(unique(v)),
                                               FUN.VALUE = integer(1)),
                    stringsAsFactors = FALSE)
  path <- file.path(out_dir,
                    paste0("tie_failure_attainability_R_", cancer, ".tsv"))
  write.table(out, path, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  published value forced (all %d states): %d of %d\n",
              N_STATES, sum(n_pub == N_STATES), length(ids)))
  cat(sprintf("  our value drawn at least once: %d of %d\n",
              sum(n_mine > 0), length(ids)))
  cat(sprintf("written: %s\n", path))
}
