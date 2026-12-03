# Export METAFlux's bundled model pieces needed by the v2.0 evaluation and the S.v audit (spec docs/revision_spec_codefixes.md
# sec 1-2). Reads METAFlux:::Hgem (METAFlux @ c904a9c, env shared_conda_envs/metaflux); writes
#   <out_tsv>            exchange reactions: pathway 'Exchange/demand reactions' with exactly one non-zero S entry
#   <out_dir>/metaflux_S_triplets.tsv.gz   compartment-resolved S (row index 1-based, reaction id, coefficient) for the audit
# usage: Rscript export_metaflux_exchange.R <out_tsv> [<out_dir_for_S_triplets>]
a <- commandArgs(TRUE); out <- a[1]; sdir <- if (length(a) > 1) a[2] else NA
suppressPackageStartupMessages({library(METAFlux); library(Matrix)})
H <- METAFlux:::Hgem
data("human_gem"); data("human_blood")
S <- as(H$S, "TsparseMatrix")
stopifnot(identical(as.character(human_gem$ID), as.character(H$Reaction)))
ex <- which(H$pathway == "Exchange/demand reactions")
nz <- Matrix::colSums(H$S[, ex, drop = FALSE] != 0)
keep <- ex[nz == 1]
row_of <- sapply(keep, function(j) which(H$S[, j] != 0))
coef_of <- sapply(seq_along(keep), function(i) H$S[row_of[i], keep[i]])
eq <- as.character(human_gem$EQUATION[keep])
lhs <- sub("\\s*(<=>|=>|<=).*$", "", eq)
met <- sub("\\[([a-z]+)\\]$", "", trimws(lhs)); comp <- sub("^.*\\[([a-z]+)\\]$", "\\1", trimws(lhs))
df <- data.frame(hmr_id = H$Reaction[keep], metaflux_col = keep, metaflux_S_row = row_of, coef = coef_of, equation = eq,
                 metaflux_met_name = met, compartment = comp, rev = as.numeric(H$rev[keep]),
                 in_human_blood = H$Reaction[keep] %in% human_blood$reaction_name, stringsAsFactors = FALSE)
write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("exchange/demand reactions", length(ex), "single-metabolite", length(keep), "dropped (nnz != 1)", sum(nz != 1),
    "compartments", paste(names(table(comp)), table(comp), collapse = ","), "in human_blood", sum(df$in_human_blood), "\n")
if (!is.na(sdir)) {
  tr <- data.frame(row = S@i + 1L, rxn = H$Reaction[S@j + 1L], coef = S@x)
  con <- gzfile(file.path(sdir, "metaflux_S_triplets.tsv.gz"), "w"); write.table(tr, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat("S triplets", nrow(tr), "dims", dim(H$S), "\n")
}
