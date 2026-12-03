# METAFlux full run (Step 6), BULK mode (user decision 2026-11-24): METAFlux::calculate_reaction_score -> METAFlux::compute_flux
# (upstream functions, unmodified), medium = human_blood, Human-GEM bundled with METAFlux @ c904a9c.
#  spot/cell units : each shared micropool = one profile; input = log1p(<unit>.micropooled_cp10k[.hs].tsv.gz) (natural log).
#  pseudobulk units: input = <unit>.log1p_cp10k[.hs].tsv.gz (already log1p CP10k).
#  mouse units use the shared human one-to-one orthologue files (*.hs.*).
# usage: Rscript run_metaflux_bulk.R <ti_dir> <dataset> <unit> <species> <unit_kind> <outdir>
a <- commandArgs(TRUE); ti <- a[1]; ds <- a[2]; unit <- a[3]; sp <- a[4]; kind <- a[5]; out <- a[6]
dir.create(out, recursive = TRUE, showWarnings = FALSE); set.seed(20261122)
suppressPackageStartupMessages({library(METAFlux); library(data.table); library(jsonlite)})
data("human_blood")
base <- file.path(ti, ds, unit); hs <- if (sp == "mouse") ".hs" else ""
rd <- function(f) { d <- fread(cmd = paste("gzip -dc", shQuote(f)), sep = "\t"); g <- d[[1]]; m <- as.matrix(d[, -1, with = FALSE]); rownames(m) <- g; m }
t0 <- proc.time()[["elapsed"]]
info <- list(dataset = ds, unit = unit, species = sp, unit_kind = kind, mode = "bulk compute_flux", medium = "human_blood",
             metaflux = as.character(packageVersion("METAFlux")), osqp = as.character(packageVersion("osqp")), seed = 20261122, start = format(Sys.time()))
if (kind == "pseudobulk") {
  f <- paste0(base, ".log1p_cp10k", hs, ".tsv.gz"); x <- rd(f); info$transform <- "none (input already log1p CP10k)"
} else {
  f <- paste0(base, ".micropooled_cp10k", hs, ".tsv.gz"); x <- log1p(rd(f)); info$transform <- "log1p (natural) of mean CP10k per micropool"
  mp <- fread(paste0(base, ".micropools.tsv"), sep = "\t")
  mp[, profile := paste0("cluster_", microcluster)]
  stopifnot(setequal(unique(mp$profile), colnames(x)))
  mp[, pool_n_spots := .N, by = profile]
  fwrite(mp[, .(spot_id, microcluster, profile, pool_n_spots)], file.path(out, "spot_to_pool.tsv.gz"), sep = "\t")
  info$n_spots <- nrow(mp)
}
info$input <- f; info$input_bytes <- file.size(f)
x <- x[!duplicated(rownames(x)), , drop = FALSE]
info$n_profiles <- ncol(x); info$n_genes_input <- nrow(x)
cat("unit", ds, unit, "profiles", ncol(x), "genes", nrow(x), "\n")
scores <- calculate_reaction_score(as.data.frame(x)); info$t_scores_s <- proc.time()[["elapsed"]] - t0
flux <- compute_flux(mras = scores, medium = human_blood)
info$n_reactions <- nrow(flux); info$n_na <- sum(is.na(flux))
fwrite(data.table(reaction = rownames(flux), signif(as.data.frame(flux), 6)), file.path(out, "metaflux_flux.tsv.gz"), sep = "\t")
info$elapsed_s <- proc.time()[["elapsed"]] - t0; info$end <- format(Sys.time())
write_json(info, file.path(out, "run_info.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("DONE elapsed_s", info$elapsed_s, " profiles", ncol(flux), " NA", info$n_na, "\n")
