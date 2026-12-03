"""Public data manifest of the benchmark datasets (from the canonical docs/data_manifest.tsv): licence, benchmark role and
whether the dataset can be / is redistributed as a SpatialMetabBench bundle. Usage: python build_data_manifest.py <smb_root> <out.tsv>"""
import sys, re
import pandas as pd
ROOT, OUT = sys.argv[1], sys.argv[2]
M = pd.read_csv(f"{ROOT}/docs/data_manifest.tsv", sep="\t", dtype=str).fillna("")
M = M[M.analysis_use.str.contains("include", case=False)].drop_duplicates("dataset_id")
ROLE = {"sma_vicari2024": "within-tissue, primary tier", "desi_visium_godfrey2025": "within-tissue, primary tier",
        "williams2026_magpie_lung": "within-tissue, secondary tier", "hu2024_ccrcc": "within-tissue, secondary tier"}
def redistribution(r):
    lic, ds = r.licence.lower(), r.dataset_id
    if ds.startswith("kpmp") or "kpmp" in lic or "dua" in lic or "restricted" in r.status.lower():
        return "no", ("KPMP open-access tier terms (research use only, no re-identification, citation statement; no CC licence); "
                      "excluded from bundles by project policy" if "kpmp" in (ds + lic) else "restricted access; never redistributed")
    if "nc" in re.sub(r"[^a-z]", " ", lic).split() or "by-nc" in lic or "by nc" in lic:
        return "no", "non-commercial licence component (incompatible with an open bundle)"
    if "cc0" in lic or "cc-by" in lic or "cc by" in lic:
        if ds == "desi_visium_godfrey2025":
            return "yes", "CC0 source; redistributed as the v0.1.0 example bundle (derived data CC-BY-4.0)"
        return "possible", "open licence (CC0 / CC-BY) on at least the main component; check every component; bundle not built in v0.1.0"
    return "unclear", "licence not explicit in the repository record; check before redistribution"
rows = []
for _, r in M.iterrows():
    red, why = redistribution(r)
    rows.append(dict(dataset_id=r.dataset_id, benchmark_role=ROLE.get(r.dataset_id, "unit-level / reference test" if r.dataset_id not in ROLE else ""),
                     species=r.species, tissue=r.tissue, st_platform=r.st_platform, msi_platform=r.msi_platform, n_sections=r.n_sections,
                     citation=r.citation, doi=r.doi, accessions=r.accessions, repository_urls=r.repository_urls, licence=r.licence,
                     redistributable=red, redistribution_note=why,
                     in_example_bundle_v0_1_0="yes (all 7 sections)" if r.dataset_id == "desi_visium_godfrey2025" else "no",
                     raw_size_gb=r.on_disk_gb))
D = pd.DataFrame(rows)
D.to_csv(OUT, sep="\t", index=False)
print(D[["dataset_id", "benchmark_role", "licence", "redistributable"]].to_string(index=False))
