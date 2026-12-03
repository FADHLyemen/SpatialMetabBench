# Example bundle `desi_visium_godfrey2025` — provenance

**Source data.** Godfrey TM, Shanneik Y, Zhang W, Tran T, Verbeeck N, Patterson NH, Jackobs FE, Nagi C, Ramineni M, Eberlin LS.
*Integrating Ambient Ionization Mass Spectrometry Imaging and Spatial Transcriptomics on the Same Cancer Tissues to Identify
RNA-Metabolite Correlations.* Angew Chem Int Ed 2025;64(24):e202502028, doi:10.1002/anie.202502028. Data: Harvard Dataverse
doi:10.7910/DVN/GZFCWC (v1), licence **CC0 1.0**.
7 tissue sections (4 breast cancer: BC_515 sections 1 and 2 from one patient, BC_525, BC_823; 3 lung adenocarcinoma: LC_091, LC_170,
LC_276) with DESI-MSI and Visium on the **same** section. The MSI annotations combine the authors' tables and third-party
METASPACE annotations; they were harmonised to annotation levels A–D by the benchmark (A/B = MS/MS- or standard-confirmed).

**Processing.** These are derived data of the canonical benchmark pipeline at tag `benchmark-v2.0`. The commit hashes are in
`bundle.json`, and the export script is `tools/build_bundle/export_bundle.py` with its log. Processing steps:
- MSI was TIC-normalised and log1p-transformed, then registered to Visium spots. The registration median error per section is
  in `obs.parquet`; QC passes at ≤ 110 µm, and 4 of 7 sections pass.
- Visium spots outside the MSI were dropped.
- Tissue domains are the pathologist annotation.
- Expression is log1p CP10k, restricted to the 2,661 genes of the producer/consumer gene-set universe.
- Producer/consumer gene sets per MSI feature come from Human-GEM (Human1) reaction roles and lipid-class rules.
- Donor (patient) labels come from the dataset README.

**Contents.**
- `reference/`: canonical benchmark-v2.0 statistics of the baselines, the 100 random gene sets and the 7 tools for this dataset, read-only copies.
- `example_predictions/`: the 7 tools' feature-level predictions. The export re-evaluated them with the canonical harness and
  reproduced every canonical section statistic exactly (`reference/export_validation_tools.tsv`).
- `example_raw/`: raw MEBOCOST (7 sections), GAZE and METAFlux (LC_170) outputs, for the adapter tests.
- `msr/`: the canonical Moran eigenvectors of degenerate eigenspaces (eigenvalue −1, multiplicity 0–13 per section) and the Moran spectra.

**Licence of the bundle.** CC-BY-4.0, because it contains identifier maps and gene sets derived from Human-GEM (CC-BY-4.0).
The source measurements are CC0. Tool outputs are results of running the cited tools; cite the tool when you use its output.

**Required citations.** Godfrey et al. 2025 (above); Human-GEM: Robinson JL et al., Sci Signal 13, eaaz1482 (2020),
doi:10.1126/scisignal.aaz1482; the SpatialMetabBench benchmark (CITATION.cff).

**Integrity.** `SHA256SUMS` (check with `smb verify --bundle <dir>`).

Not included: the other benchmark datasets.
- SMA (Vicari et al. 2024): the Mendeley component is CC BY-NC 3.0, which is incompatible with an open bundle.
- MAGPIE and ccRCC: CC-BY-4.0 sources; candidates for later bundles.
- KPMP: data-use agreement, never redistributed.

See `data_manifest.tsv`.
