# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
"""Copy the recorded per-unit tool wrappers, environment locks and the Godfrey full-run log rows of the canonical project
into SpatialMetabBench/adapters/ (provenance records for docs/adapters.md). Site-specific paths are redacted in the run-log
excerpts and the generated command list ($SMB_ROOT = project root, $ENVS = shared conda env prefix); wrapper scripts are
copied byte-identical (they keep their original paths as a record). Usage: python collect_adapter_records.py <smb_root> <out_adapters_dir>"""
import os, sys, shutil, glob, hashlib, re
import pandas as pd
ROOT, OUT = sys.argv[1], sys.argv[2]
DS = "desi_visium_godfrey2025"
RED = [(ROOT, "$SMB_ROOT"), ("<SHARED_ENVS>", "$ENVS"), ("<PROJECT_STORAGE>", "$TURBO"),
       ("<HOME>", "$HOME"), ("<slurm_account>", "<slurm_account>"), ("<user>", "<user>")]
def red(s):
    s = str(s)
    for a, b in RED: s = s.replace(a, b)
    return s
WRAP = {
    "compass": ["code/envs/compass/full_job.sh", "code/envs/compass/full_worker.sh", "code/envs/compass/merge_units.py", "code/envs/compass/prep_compass_input.py"],
    "scfea": ["code/benchmark/tool_runs/scfea/prep_scfea_input.py", "code/benchmark/tool_runs/scfea/scfea_seeded.py"],
    "metaflux": ["code/envs/metaflux/run_metaflux_bulk.R", "code/reference/export_metaflux_exchange.R"],
    "sccellfie": ["code/envs/sccellfie/run_sccellfie.py"],
    "mebocost": ["code/identify/tool_runs/run_mebocost.py"],
    "mgfea": ["code/benchmark/tool_runs/mgfea/run_mgfea.py"],
    "gaze": ["code/identify/tool_runs/run_gaze.py"],
    "tool_inputs": sorted(glob.glob(f"{ROOT}/code/reference/tool_inputs/*.py")),
}
man = []
for tool, files in WRAP.items():
    d = os.path.join(OUT, "wrappers", tool); os.makedirs(d, exist_ok=True)
    for f in files:
        src = f if f.startswith("/") else f"{ROOT}/{f}"
        if not os.path.exists(src): man.append((tool, red(src), "MISSING", "")); continue
        shutil.copy2(src, d)
        man.append((tool, red(src), os.path.join("wrappers", tool, os.path.basename(src)), hashlib.sha256(open(src, "rb").read()).hexdigest()))
locks = os.path.join(OUT, "env_locks"); os.makedirs(locks, exist_ok=True)
for t in ["compass", "scfea", "metaflux", "sccellfie", "mebocost", "mgfea", "gaze", "smb-py"]:
    for f in sorted(glob.glob(f"{ROOT}/code/envs/locks/{t}.*")):
        shutil.copy2(f, locks); man.append((t, red(f), os.path.join("env_locks", os.path.basename(f)), hashlib.sha256(open(f, "rb").read()).hexdigest()))
pd.DataFrame(man, columns=["tool", "source", "copied_to", "sha256"]).to_csv(os.path.join(OUT, "RECORDS_MANIFEST.tsv"), sep="\t", index=False)
rl = os.path.join(OUT, "run_logs"); os.makedirs(rl, exist_ok=True)
cmds = []
for t in ["compass", "scfea", "metaflux", "sccellfie", "mebocost", "mgfea", "gaze"]:
    R = pd.read_csv(f"{ROOT}/results/benchmark/tool_runs/{t}/run_log.tsv", sep="\t", dtype=str).fillna("")
    ph = next((c for c in ["phase", "run_type", "stage", "run_phase"] if c in R and R[c].str.lower().eq("full").any()), None)
    X = R[R[ph].str.lower().eq("full")] if ph else R
    if "dataset" in X:
        X = X[X.dataset.eq(DS) | X.dataset.eq("")] if t == "compass" else X[X.dataset.eq(DS)]
    X = X.map(red) if hasattr(X, "map") else X.applymap(red)
    X.to_csv(os.path.join(rl, f"{t}.{DS}.full.tsv"), sep="\t", index=False)
    c = next((x for x in X.get("command", pd.Series(dtype=str)) if x), "")
    cmds.append((t, len(X), c))
with open(os.path.join(OUT, "RECORDED_COMMANDS.md"), "w") as fh:
    fh.write(f"# Recorded full-run commands ({DS}, first logged unit per tool; paths redacted)\n\n")
    for t, n, c in cmds:
        fh.write(f"## {t} ({n} logged full-run rows for {DS})\n\n```\n{c}\n```\n\n")
print(pd.DataFrame(man).groupby(0).size().to_dict(), [(t, n) for t, n, _ in cmds])
