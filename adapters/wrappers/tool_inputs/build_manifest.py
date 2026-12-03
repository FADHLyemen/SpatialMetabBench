#!/usr/bin/env python
"""Build manifest.tsv, CHECKSUMS.sha256 and README.md for data/processed/tool_inputs from the per-unit <unit>.json files."""
import os, sys, json, glob, argparse, datetime
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ti_common import hcop_one_to_one, code_sha, CELLS_PER_POOL, COMPASS_MC, sha256_file

ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--datasets", required=True); a = ap.parse_args()
OUT = a.out; DS = a.datasets.split(",")
def mdtab(df):
    try: return df.to_markdown(index=False)
    except ImportError:
        cols = list(df.columns); out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
        out += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]; return "\n".join(out)
rows, ck = [], []
pilot = pd.read_csv(f"{OUT}/PILOT.tsv", sep="\t")
pil = set(zip(pilot.dataset, pilot.unit))
for ds in DS:
    for j in sorted(glob.glob(f"{OUT}/{ds}/*.json")):
        m = json.load(open(j)); f = m["files"]
        r = dict(dataset=ds, unit=m["unit"], path=f"{OUT}/{ds}/{f['h5ad']}", n_spots=m["n_spots"], n_genes=m["n_genes"], species=m["species"],
                 human_symbol_mapped_fraction=m["human_symbol_mapped_fraction"], checksum=m["checksums"][f["h5ad"]],
                 unit_kind=m["unit_kind"], unit_label=m["unit_label"], n_pools=m["n_pools"] if m["n_pools"] is not None else "",
                 human_symbol_mapped_count_fraction=m["human_symbol_mapped_count_fraction"], n_sections=m["n_sections"], n_subjects=m["n_subjects"],
                 median_total_counts=m["median_total_counts"], n_dropped_zero_count_obs=m["n_dropped_zero_count_obs"],
                 content_sha256=m["content_sha256"], pilot=(ds, m["unit"]) in pil, code_sha=m["code_sha"], seed=m["seed"])
        for k in ("counts_tsv", "log1p_cp10k_tsv", "counts_hs_tsv", "log1p_cp10k_hs_tsv", "micropools_tsv", "micropooled_cp10k_tsv",
                  "micropooled_counts_tsv", "micropooled_cp10k_hs_tsv"):
            r[k] = f.get(k, "")
        rows.append(r)
        for fn, h in m["checksums"].items(): ck.append(f"{h}  {ds}/{fn}")
M = pd.DataFrame(rows); M.to_csv(f"{OUT}/manifest.tsv", sep="\t", index=False)
open(f"{OUT}/CHECKSUMS.sha256", "w").write("\n".join(ck) + "\n")
H = hcop_one_to_one()
S = M.groupby(["dataset", "species", "unit_kind"]).agg(n_units=("unit", "size"), n_obs=("n_spots", "sum"), n_genes=("n_genes", "max"),
        hs_frac=("human_symbol_mapped_fraction", "median"), hs_count_frac=("human_symbol_mapped_count_fraction", "median"),
        n_pools=("n_pools", lambda s: int(pd.to_numeric(s, errors="coerce").fillna(0).sum())),
        dropped0=("n_dropped_zero_count_obs", "sum")).reset_index()
CSHA = ",".join(sorted(M.code_sha.astype(str).unique()))
tot_bytes = sum(os.path.getsize(f"{OUT}/{l.split('  ', 1)[1]}") for l in ck)
md = [f"# Shared transcriptome inputs for the Step 6 tool runs (tool_inputs_v1)",
      "", f"Built {datetime.date.today().isoformat()} by the Snakemake rules in `code/workflow/rules/tool_inputs.smk` "
      f"(scripts `code/reference/tool_inputs/`; units exported with code sha {CSHA} = scripts at git commit bb50624; seed 20261122). Every tool (Compass, scFEA, METAFlux, scCellFie, MEBOCOST, MGFEA) "
      "and every baseline reads these files and nothing else, so all methods see identical counts, spots, labels and gene names.",
      "", f"{len(M)} units, {int(M.n_spots.sum()):,} spots/cells/profiles, {len(ck)} files, {tot_bytes/1e9:.2f} GB. Index: `manifest.tsv`; file hashes: `CHECKSUMS.sha256`; pilot subset: `PILOT.tsv`.",
      "", "## Per dataset", "", mdtab(S), "",
      "## Files per unit (`<dataset>/<unit>.*`)",
      "| file | content |", "|---|---|",
      "| `<unit>.h5ad` | `X` = raw integer counts (float32 storage, values checked integral); `layers['lognorm']` = log1p(counts / total × 1e4), natural log; "
      "`obs` index = spot/cell id (`<section>:<barcode>`), columns `dataset_id, section_id, subject_id, condition, disease_group, region_or_domain, domain_source, cell_type, x_um, y_um, total_counts, n_genes_detected` + dataset-specific author labels; "
      "`obsm['spatial_um']` (µm) and deconvolution proportions where Step 2 had them; `var` index = original gene symbol (made unique), columns `gene_symbol, ensembl_id, ensembl_source, human_symbol, human_map_method`; `uns['provenance']`. |",
      "| `<unit>.counts.tsv.gz` | dense genes × spots raw counts; first column `gene` (original symbol). All genes, all spots of the h5ad. |",
      "| `<unit>.log1p_cp10k.tsv.gz` | same layout, log1p CP10k (6 significant digits). |",
      "| `<unit>.counts.hs.tsv.gz`, `<unit>.log1p_cp10k.hs.tsv.gz` | mouse units only: rows restricted to genes with a one-to-one human orthologue, renamed to the human symbol; values are the same numbers as the mouse files (CP10k NOT renormalised after subsetting). For tools that only have a human model. |",
      "| `<unit>.micropools.tsv` | spot → micropool membership (spot/cell units only). |",
      "| `<unit>.micropooled_cp10k.tsv.gz` | genes × pools, mean CP10k per pool, columns `cluster_<k>` — the matrix Compass itself would pass to its solver (`micropooled_data.tsv`). Use with `compass --data` without `--microcluster-size`. |",
      "| `<unit>.micropooled_counts.tsv.gz`, `<unit>.micropooled_cp10k.hs.tsv.gz` | raw count sums per pool; human-orthologue version of the pooled CP10k (mouse). |",
      "| `<unit>.json` | unit metadata: sizes, mapping fractions, content hash, file sha256, source table, code sha. |",
      "", "TSVs are gzip-compressed (level 1); pandas `read_csv(sep='\\t', index_col=0)` and R `read.delim()`/`data.table::fread()` read them directly (Compass `utils.read_data` uses `pd.read_csv(sep='\\t', index_col=0)`).",
      "", "## Normalisation and filters",
      "- No gene or spot filtering beyond dropping obs with zero total counts (count per unit in `manifest.tsv`, column `n_dropped_zero_count_obs`). All Step 2 spots are kept, including any `in_tissue == 0` spots where Step 2 kept them (column `in_tissue` where present).",
      "- CP10k uses all genes of the unit. Tool-specific transforms (e.g. scFEA's or METAFlux's own normalisation) are applied inside each tool track and logged there.",
      "", "## Micropools (Compass's own recipe)",
      f"Compass `microcluster()` from the pinned repository (`{COMPASS_MC}`, commit 6084e47, sha256 {sha256_file(COMPASS_MC)[:16]}…) is executed unmodified except that its three seeds (PCA_SEED, LEIDEN_SEED, KMEANS_SEED, default 1337) are set to 20261122. "
      f"Input = CP10k (linear; Compass logs it internally: log2(x+1) → gene filter (≥5% cells, fano) → PCA (20 PCs; note Compass fits PCA on all genes) → kNN (k = min(√n, 30)) → Gaussian-kernel Leiden → per-cluster KMeans until ≥ 0.85 × n/{CELLS_PER_POOL} pools), "
      f"`cellsPerPartition = {CELLS_PER_POOL}` (≈ spots/10 pools, `--microcluster-size 10`). Done per unit (= per section) for spot and cell units; pseudobulk units have no pools.",
      "", "## Gene identifiers and human orthologues",
      f"- Human units: `human_symbol` = original symbol. `ensembl_id` from the source table; if absent (Godfrey, Li 2024) looked up by symbol in the 10x GRCh38 gene table of the KPMP Visium objects (`ensembl_source = symbol_lookup`).",
      f"- Mouse units: HCOP orthologues shipped with Mouse-GEM v1.8.0 (`data/human2MouseOrthologs.tsv`, {H['n_rows']:,} rows). One-to-one = among the {H['n_reciprocal_best']:,} reciprocal-best rows (`best` = `bestReverse` = Yes), the HGNC id and the MGI id each occur exactly once ({H['n_one_to_one']:,} pairs). "
      "Mapped via Ensembl → MGI (Mouse-GEM `MGI_gene_ID_mapping.tsv`) first, mouse symbol second; human targets claimed by >1 mouse gene are kept only for the Ensembl-based match. "
      "Unmapped fraction per unit = 1 − `human_symbol_mapped_fraction` (by genes); `human_symbol_mapped_count_fraction` gives the share of counts on mapped genes.",
      "", "## Dataset notes",
      "- **sma_vicari2024**: 13 units = 9 mouse (6-OHDA PD model) + 4 human (PD striatum) Visium sections, split from `st_mouse` / `st_human`. Labels: author RegionLoupe/region/lesion/dopamine, stereoscope deconvolution in obsm.",
      "- **desi_visium_godfrey2025**: 7 sections; author pathology labels (`region_or_domain`) and Seurat clusters. The author SCT layer is not exported.",
      "- **openfish_li2026**: 9 sections, OpenFISH cells (110-gene panel; whole-transcriptome tools will have low gene coverage).",
      "- **williams2026_magpie_lung**: 9 Visium sections (control_d21_1 and control_d21_3 are not registered to MSI in Step 2; exported for completeness).",
      "- **hu2024_ccrcc**: the 5 harmonised Visium samples.",
      "- **kriel2026_smint_glioma**: 1 unit, `P1_xenium` = author SMINT re-segmentation (339 genes) — the cell set that the Ven2C MSI author cell aggregate refers to. Raw Xenium segmentation and ST-only ven5 are not exported. Ensembl ids copied from the raw Xenium gene table.",
      "- **kpmp_visium**: Visium sections of every participant with Visium and KPMP spatial metabolomics or lipidomics MSI (from `region_level_matching.tsv`, section metadata only; no MSI intensities read). "
      "PT/non-PT labels from `data/processed/kpmp_regions/visium_region_labels.parquet` (`kpmp_region_compartment`, `_compartment_fine`, `_zone`, deconvolution fractions). "
      "`kpmp_region_zone` is the Visium deconvolution zone; the MSI ion-based zone failed validation and is not used. Extra unit `participant_compartment_pseudobulk` = raw-count sums per participant × {all, proximal_tubule, non_proximal, mixed}.",
      "- **kidney_regional_scrna_ransick2019**: Step 2's harmonised h5ad stored log1p(CP10k) in `X` until the 2026-11-25 fix (benchmark-v1.2; X now = raw counts, author values in layer `log1p_cp10k_author`), because the GEO `*_DGE_final` matrix is normalised (expm1 row sums = 10,000). "
      "Integer UMI counts were therefore taken from the raw GEO `GSE129798_Mouse_Adult_DGE.tar.gz` for exactly the final cells, and validated against the final matrix (numbers in each unit's json). "
      "12 cell-level units (zone × animal) + `region_pseudobulk` (animal × cortex/outer/inner medulla, 12 profiles).",
      "- **kidney_iri_visium_xenium_humphreys2025**: 6 Visium sections (Sham, Hour4, Hour12, Day2, Day14, Week6; one section per timepoint) + `region_pseudobulk` (section × deconvolution region).",
      "- **kidney_regional_atlas_li2024**: RNA by region — `region_pseudobulk` (donor × region, summed over cell types) and `region_celltype_pseudobulk` (donor × region × cell type) from Step 2's pseudobulk (81 genes absent from the reference list were dropped in Step 2). Regions include ureter and renal artery samples; the kidney comparison uses cortex/medulla/papilla.",
      "", "## Reproducibility and versioning",
      "- `checksum` (manifest) / `CHECKSUMS.sha256` are byte-level sha256 of the files of THIS export; verify with `cd data/processed/tool_inputs && sha256sum -c CHECKSUMS.sha256`.",
      "- Re-running the rules reproduces the data but not the bytes of `.h5ad` / `.tsv.gz` (HDF5 metadata, `uns['provenance']['created']`, gzip header mtime). "
      "The reproducibility key is `content_sha256` (sha256 over X indptr/indices/data, obs names and gene names); a re-export of two units (Godfrey LC_170, KPMP pilot) gave identical `content_sha256` and byte-identical micropool membership.",
      "- Units are skipped on re-run when their json records the current code sha (hash of all scripts in `code/reference/tool_inputs/` + the Compass microclustering source). `build_manifest.py` was edited after the export (README text only), so a forced re-run regenerates every unit (same content).",
      "", "## Pilot subset", "", mdtab(pilot), ""]
open(f"{OUT}/README.md", "w").write("\n".join(md))
print(f"manifest: {len(M)} units; files {len(ck)}; {tot_bytes/1e9:.2f} GB")
