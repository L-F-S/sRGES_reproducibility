# Emits the per-signature scores of Bin Chen 2017's own cmap_score_new, run on
# his own inputs under several RNG states, so that the signatures his code
# fails to reproduce can be named rather than counted.
#
# rerun_binchen_rges_tie_spread.R reports only the rate at which his code
# reproduces his published all_lincs_score.csv, over a subsample. A rate match
# does not establish that another implementation's failures are the same
# signatures. This script scores every published signature under three RNG
# states and writes the scores next to the published value, one row per
# signature, so the failing sets can be intersected.
#
# Inputs : <bundle>/raw/lincs/lincs_signatures_cmpd_landmark.RData,
#          <bundle>/<cancer>/<cancer>_sig.csv, <bundle>/<cancer>/all_lincs_score.csv,
#          and cmap_score_new from the authors' core_functions.R.
# Outputs: other_outputs/rges_chen_rerun_ids_<cancer>.tsv, columns
#          id, published, state_<seed> (one per seed). No input is written to.
#
# Usage  : Rscript src/rerun_binchen_rges_ids.R
#
# Paths are literal because this sources third-party R and cannot import
# conf.py; `bundle` mirrors conf.BC_DISEASE_DATA and `src` the fetched sources.

bundle <- "/home/signorini/data/BinChen2017/data/data"
src <- "/home/signorini/binchen_review/sources/chen2017_code/RGES_paper_code_2017"
out_dir <- "/home/signorini/binchen_review/other_outputs"

# cmap_score_new occupies the first 77 lines of core_functions.R; the rest of
# that file needs a database connection we do not have.
source(textConnection(paste(readLines(file.path(src, "core_functions.R"))[1:77],
                            collapse = "\n")))
load(file.path(bundle, "raw", "lincs", "lincs_signatures_cmpd_landmark.RData"))
gene.list <- rownames(lincs_signatures)

SEEDS <- c(101, 202, 303)

for (cancer in c("LIHC", "BRCA", "COAD")) {
  sig <- read.csv(file.path(bundle, cancer, paste0(cancer, "_sig.csv")))
  dzs <- subset(sig, !is.na(landmark))
  dz_genes_up   <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange > 0]))
  dz_genes_down <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange < 0]))
  ref <- read.csv(file.path(bundle, cancer, "all_lincs_score.csv"),
                  colClasses = c(id = "character"))
  ids <- ref$id
  out <- data.frame(id = ids, published = ref$cmap_score,
                    stringsAsFactors = FALSE)

  for (seed in SEEDS) {
    t0 <- Sys.time()
    set.seed(seed)
    scores <- vapply(ids, function(sid) {
      ces <- data.frame(gene.list,
                        rank(-1 * lincs_signatures[, sid], ties.method = "random"))
      colnames(ces) <- c("ids", "rank")
      cmap_score_new(dz_genes_up, dz_genes_down, ces)
    }, FUN.VALUE = numeric(1))
    out[[paste0("state_", seed)]] <- as.numeric(scores)
    cat(sprintf("%s seed %d: %d signatures, %.1f min\n", cancer, seed,
                length(scores),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  path <- file.path(out_dir, paste0("rges_chen_rerun_ids_", cancer, ".tsv"))
  write.table(out, path, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("written: %s\n", path))
}
