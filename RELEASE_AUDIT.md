# Pre-publication audit — SpatialMetabBench v0.2.0 (2026-12-03)

Scope: the complete source tree to be published, the git history of the private v0.1.0 repository, the example-bundle release
asset (`smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz`, unchanged since v0.1.0) and the licences of everything
redistributed. Result: **pass, after the redactions and history rebuild below**. Open points for the authors are under 6.

## 1. Site-specific strings (paths, user / host names, accounts)
Search: case-insensitive regular expressions over every text file and over every blob in every commit of the private
repository. The patterns covered institutional storage mount points and allocation names, home and scratch directories, the
local user name, the Slurm account, HPC login and compute-node host names and their domain, the workstation host name,
project-directory names, e-mail addresses, and token formats (GitHub `ghp_` / `github_pat_`, Hugging Face `hf_`, AWS `AKIA`,
private-key headers).

| finding (v0.1.0 tree) | files | action |
|---|---|---|
| storage / project / home / scratch paths, user name, Slurm account, node and workstation host names in provenance records (wrapper scripts, run-log excerpts, environment locks, `RECORDS_MANIFEST.tsv`, build scripts), test logs (incl. JUnit `hostname=`) and the executed tutorial outputs | 28 files, 359 occurrences | replaced by placeholders (`<SMB_ROOT>`, `<SHARED_ENVS>`, `<PROJECT_STORAGE>`, `<HOME>`, `<CONDA_ENVS>`, `<JOB_WORKDIR>`, `<user>`, `<slurm_account>`, `<cluster-node>`, `<cluster-domain>`, `<workstation>`); see `adapters/REDACTION.md` |
| host/cluster names embedded in file names of environment locks | 27 files | renamed (`*.cluster-shared.*`, `*.workstation.*`); references updated |
| tracked Snakemake cache `.snakemake/iocache` | 1 | removed; `.snakemake/` added to `.gitignore` |
| comment naming the institutional storage product | 1 | reworded |
| tokens / private keys | 0 | none found |
| e-mail addresses | 1 | only the non-routable commit identity `build@spatialmetabbench.invalid` (kept) |

The wrapper scripts are now marked as **redacted records** in a header line and in `docs/adapters.md`: they are provenance,
not runnable as-is. Their scored commands, configurations, tool versions and commits are unchanged. The sha256 values in
`RECORDS_MANIFEST.tsv` refer to the unredacted originals.

New v0.2.0 files (test logs `test_reports/v0.2.0/`, re-executed tutorial) were produced on the workstation and passed through
the same redaction before commit. A final scan of the published tree finds **0** matches of any pattern.

## 2. Git history
The private repository had 2 commits (`62184a2`, `1e78289`) and the tag `v0.1.0`. Site strings (storage paths, user name, cluster
domain, node names) occur in 19 files of `62184a2` and 21 files of `1e78289` (wrapper scripts, environment locks, run logs, test logs,
tutorial). **History was therefore not pushed.** The public
repository was created from the cleaned tree as a fresh, single-root history (one commit for v0.2.0, tag `v0.2.0`). The tag
`v0.1.0` is not published, and its code is contained in v0.2.0 (`CHANGELOG.md`). The private repository on project storage keeps
its full history, and v0.2.0 was committed there on top of it. That repository must never be pushed to a public remote; push only
from the public clone.

## 3. Licences

| component | licence (verified against) | redistributed in | status |
|---|---|---|---|
| SpatialMetabBench code | MIT (`LICENSE`) | repository | ok |
| Example bundle (Godfrey 2025 DESI-MSI + Visium, derived) | source CC0 1.0 (Harvard Dataverse doi:10.7910/DVN/GZFCWC; `data_manifest.tsv`: redistributable = yes) | release asset | ok; bundle licensed CC BY 4.0 because of Human-GEM content |
| Gene sets, identifier maps from Human-GEM | CC-BY-4.0 (SysBioChalmers/Human-GEM `LICENSE.md`) | bundle `reference_maps/`, `features.parquet` | ok, attribution in README / PROVENANCE / CITATION.cff |
| Compass outputs | BSD-3-Clause (package metadata; GitHub wagnerlab-berkeley/Compass `LICENSE.md`) | bundle `example_predictions/` | ok, attribution |
| scFEA outputs | **academic, non-commercial use** of the software (GitHub changwn/scFEA `LICENSE`) | bundle `example_predictions/scFEA.parquet`; metabolite-name map entries | see 6 (open point); no scFEA code, module or model files redistributed |
| METAFlux outputs and exchange map | MIT + file LICENSE (R `DESCRIPTION`; GitHub KChen-lab/METAFlux) | bundle `example_raw/metaflux/`, `reference_maps/metaflux_exchange_map.tsv` | ok, attribution |
| scCellFie outputs, reaction map | MIT (package metadata; GitHub earmingol/scCellFie `LICENSE.txt`) | bundle | ok, attribution |
| MEBOCOST outputs | BSD-3-Clause (tool `LICENSE`; GitHub kaifuchenlab/MEBOCOST) | bundle `example_raw/mebocost/` | ok, attribution |
| MGFEA outputs (+ STAGATE) | MIT (tool `LICENSE`; GitHub sunwenzhilab/MGFEA, zhanglabtools/STAGATE) | bundle | ok, attribution |
| GAZE outputs | MIT (GAZE and gaze-reproducibility `LICENSE`) | bundle `example_raw/gaze/` | ok, attribution |
| Environment locks (package lists) | lists of names and versions, no package content | repository | ok |
| SMA (Vicari 2024; Mendeley component CC BY-NC 3.0) | `data_manifest.tsv`: redistributable = no | **not included** (no SMA measurements, spots or per-metabolite values; see 6 for 90 summary rows) | ok |
| KPMP (all tiers) | `data_manifest.tsv`: redistributable = no | **not included** (no KPMP rows anywhere; checked every bundle table and `tests/data/`) | ok |
| `tests/data/` (new) | benchmark statistics for the Godfrey dataset only (stats-v3 / null-v3 tables, no measurements) | repository | ok |

Bundle check: all 17 `reference/` tables and 5 `reference_maps/` tables were read. Every table with a `dataset` column contains
only `desi_visium_godfrey2025`. The exception is `canonical_scores_long.parquet`: it holds 90 rows with `dataset = pooled_primary`,
each a method-level cross-dataset summary statistic (`re_mean_rho_pooled` / `re_mean_prho_pooled` over SMA + Godfrey). No string
matching SMA or KPMP occurs in any column.

## 4. Statistics changes and reproduction (v0.2.0)
- Canonical benchmark-v2.0 numbers: exact reproduction tests pass. On the canonical MKL build, max |Δ| is 0 at the dataset and
  metabolite levels, ≤ 2e-16 at the section level, ≤ 1e-16 for TOST and 4.3e-7 for A1 (A1 is stored with 6 significant
  digits). On a fresh OpenBLAS venv every column is within the v0.1.0 tolerances.
- The new denominators and valid-replicate counts equal the benchmark's stats-v3 tables exactly. Both rules (conditional and
  worst case) reproduce the stats-v3 intervals and calls.
- The GRF sensitivity mode reproduces the benchmark's null-v3 variant c (Godfrey, metabolite bootstrap): map variances to 3e-13
  relative, endpoint estimates and CIs to 4.4e-16, TOST calls and P2 counts identically.
- Test runs on the workstation (logs in `test_reports/v0.2.0/`): fresh venv (PyPI wheels, OpenBLAS), 86 passed in 4 min 10 s;
  canonical MKL environment (GRF tests skipped), 64 passed in 1 min 34 s. The tutorial executed 17 code cells with 0 errors
  in 3 min 41 s.

## 5. Release contents
- Repository: source tree as audited above (no data files except the bundle metadata `bundle.json`, `SHA256SUMS`,
  `PROVENANCE.md`, and `tests/data/`).
- Release `v0.2.0` assets: the example-bundle tarball (unchanged, SHA256 `06a3f664a412d7c385045e1b2415aed071dd651f86d2271ba1e6d5d08d89bd41`),
  the source zip of tag `v0.2.0`, and `SHA256SUMS`.

## 6. Open points for the authors
1. **scFEA licence.** scFEA is licensed for academic, non-commercial use. Its licence text restricts use of the software, not
   its outputs. The bundle redistributes scFEA *outputs* (feature-level predictions on CC0 data, with attribution) under the
   bundle's CC BY 4.0, and the README states the scFEA terms. If you prefer a strictly permissive bundle, remove
   `example_predictions/scFEA.parquet` in a future bundle version. The scFEA reproduction test would then become a skip.
2. **Cross-dataset summary rows.** 90 `pooled_primary` summary statistics in `canonical_scores_long.parquet` derive in part from
   SMA (CC BY-NC 3.0 component). They are published benchmark results (one number per method and metric, as in a results
   table), not SMA data, and they were kept. To remove them, re-export the bundle; this changes its checksum.
3. **Placeholders** in `.zenodo.json` and `CITATION.cff` (authors, affiliations, ORCIDs, manuscript DOI) and in the README DOI
   badge: see `ZENODO_CHECKLIST.md`.
4. The private repository on project storage keeps its unredacted history. Never add a public remote to it.
