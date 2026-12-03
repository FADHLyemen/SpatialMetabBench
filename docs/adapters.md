# Tool adapters (benchmark-v2.0)

The benchmark ran each tool once per **unit**. For spatial data, a unit is one Visium section. The tools ran on the shared
tool inputs: raw counts and log1p CP10k of the section, plus `micropools`, i.e. about 10 spatially adjacent spots
summed for the pool-based tools Compass and METAFlux. The tool inputs were built by `adapters/wrappers/tool_inputs/`.

Each tool's metabolite-level output was then mapped to the measured MSI features by the rule in the table below. The
adapter `spatialmetabbench.adapters.<tool>.predict(raw_output, bundle, section_id)` reproduces that mapping. For MEBOCOST
(7 sections), GAZE (LC_170) and METAFlux (LC_170), the adapter reproduces the canonical feature-level predictions
exactly (`tests/test_adapters.py`).

Provenance files:
- Recorded per-unit wrappers: `adapters/wrappers/<tool>/`. These are redacted records: site paths, user and host names were replaced by placeholders for the public release, so the scripts are not runnable as-is (`adapters/REDACTION.md`).
- Environment locks: `adapters/env_locks/`.
- Full-run log rows for the example dataset, with site paths redacted: `adapters/run_logs/<tool>.desi_visium_godfrey2025.full.tsv`.
- First recorded command per tool: `adapters/RECORDED_COMMANDS.md`.
- Source paths and sha256 of every copied file: `adapters/RECORDS_MANIFEST.tsv` (checksums refer to the unredacted originals).

Command templates below use these placeholders:
- `$ENVS`: prefix of the conda environments;
- `$TI`: tool-input directory;
- `<unit>`: section id;
- `<sp>`: human or mouse;
- `<kind>`: spots or pseudobulk.

The seed was 20261122 throughout.

| tool | version | per-unit command (as recorded in the Snakemake rule `tool_<tool>_unit`) | resources | output read | output → metabolite (v2.0) |
|---|---|---|---|---|---|
| **Compass** [Wagner et al., Cell 2021, doi:10.1016/j.cell.2021.05.045] | wagnerlab-berkeley/Compass @6084e47 (pkg 1.0.0), RECON2_mat, λ = 0, Gurobi 12.0.1 | `full_job.sh plan_wave1.tsv` → one `full_worker.sh` srun step per single-CPU chunk of micropools (`prep_compass_input.py`), then `merge_units.py` | 159 CPUs, 2 GB/CPU, 11.7 h wall (all 20 units) | `reactions.tsv` (penalties), `model.json.gz` | potential = −log(1 + penalty); net = mean potential of producing − consuming directed reactions (transport excluded); RECON2 met → Human1 |
| **scFEA** [Alghamdi et al., Genome Res 2021, doi:10.1101/gr.271205.120] | scFEA 4c1fb76, module set M168 | `python prep_scfea_input.py $TI/<unit>.log1p_cp10k.tsv.gz expr.csv && python scfea_seeded.py 20261122 scFEA.py --moduleGene_file module_gene_m168.csv --stoichiometry_matrix cmMat_c70_m168.csv --cName_file cName_c70_m168.csv --sc_imputation True --train_epoch 100 --output_flux_file output/flux.csv --output_balance_file output/balance.csv` (mouse: `*_complete_mouse_*` files; pseudobulk: `--sc_imputation False`) | 4 CPU, 24 GB | `output/balance.csv` | metabolite balance (inflow − outflow); scFEA metabolite → Human1 |
| **METAFlux** [Huang et al., Nat Commun 2023, doi:10.1038/s41467-023-40457-w] | KChen-lab/METAFlux @c904a9c (0.0.0.9000), bulk `compute_flux` per micropool | `Rscript run_metaflux_bulk.R $TI <dataset> <unit> <sp> <kind> <out>` | 1 CPU, 8 GB | `metaflux_flux.tsv.gz` (+ micropools / `spot_to_pool.tsv.gz`) | **exchange flux** of the metabolite's Exchange/demand reaction (v > 0 secretion), HMR → MAR → single Human1 metabolite (`reference_maps/metaflux_exchange_map.tsv`; built with `export_metaflux_exchange.R`). v1.2 used net S·v (≈ 0 by construction) — corrected |
| **scCellFie** [Armingol et al., bioRxiv 2025, doi:10.1101/2025.05.09.653038] | sccellfie 0.6.3 + task_data v0.6.3 | `python run_sccellfie.py $TI/<unit>.h5ad <sp> <kind> <out> <unit> <task_data>` (OMP/MKL/NUMBA threads 1) | 1 CPU, 8 GB | `<unit>_reactions.h5ad` | max reaction activity over the scCellFie reactions mapped to Human1 reactions producing the metabolite (not z-scored) |
| **MEBOCOST** [Zheng et al., NAR 2025, doi:10.1093/nar/gkaf569] | kaifuchenlab/MEBOCOST @3e0be6f (1.2.2; sensor table Oct21_2025) | `python run_mebocost.py --h5ad $TI/<unit>.h5ad --species <sp> --unit <unit> --conf mebocost.abs.conf --out <out> --seed 20261122` | 1 CPU, 3 GB | `<unit>.mebocost_met.tsv.gz` | metabolite presence estimate (HMDB) |
| **MGFEA** [Luo et al., bioRxiv 2024, doi:10.1101/2024.06.12.598759] | MGFEA 1c12a26 + STAGATE 48ce7f8 (even pc_N wrapper fix) | `python run_mgfea.py $TI/<unit>.h5ad <sp> <out> 20261122 <kind>` (4 threads) | 4 CPU, 32 GB | `metabolite.csv.gz` | metabolite state; MGFEA metabolite → Human1 |
| **GAZE** [Novella-Rausell et al., 2026, doi:10.64898/2026.06.29.735073] | GAZE 0.2.2 (e2467ff) + gaze-reproducibility release v2026.11.11 (f8e6ecf), mode cohort | `python run_gaze.py --h5ad $TI/<unit>.h5ad --species <sp> --unit <unit> --release <gaze-reproducibility>/reproducibility --out <out> --threads 1 --seed 20261122` | 1 CPU, 4 GB | `<unit>.gaze_pred.tsv.gz`, `gaze_nodes.tsv` | predicted metabolite nodes (HMDB / KEGG → Human1) |

Common rules (all tools except scCellFie):
- Each entity is z-scored within the unit, over all rows after pool-to-spot expansion.
- A feature receives the mean z-score of all entities whose Human1 (or HMDB) ids intersect its candidate ids.
- Features a tool cannot output are *not covered*. They are never imputed.

Recommended configurations: the benchmark's separate "recommended configurations" track (Compass Human1, METAFlux single-cell
mode) is not part of benchmark-v2.0 and is not reproduced by these adapters.

Example:

```python
import spatialmetabbench as smb
from spatialmetabbench import adapters
b = smb.load_bundle("example_bundle/desi_visium_godfrey2025")
pred = adapters.predict("METAFlux", "example_bundle/desi_visium_godfrey2025/example_raw/metaflux/LC_170/metaflux_flux.tsv.gz", b, "LC_170")
```
