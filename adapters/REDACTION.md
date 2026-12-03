# Redacted records

The files under `adapters/` (wrapper scripts, run-log excerpts, environment locks, `RECORDS_MANIFEST.tsv`) and
`tools/build_bundle/` are **provenance records** of how the benchmark-v2.0 tool runs and the example bundle were produced on the
authors' institutional workstation and HPC cluster. For the public release (v0.2.0) every site-specific string was replaced by
a placeholder. Nothing else was changed:

| placeholder | stands for |
|---|---|
| `<SMB_ROOT>` / `$SMB_ROOT` | root of the benchmark project directory |
| `<SHARED_ENVS>` / `$ENVS` | directory of the shared conda environments of the tools |
| `<PROJECT_STORAGE>` / `$TURBO` | institutional project storage mount |
| `<HOME>`, `<CONDA_ENVS>` | the user's home directory / personal conda environments |
| `<JOB_WORKDIR>`, `<JOB_SCRATCH>` | per-job scratch directories of the job runner |
| `<user>`, `<slurm_account>` | user name and Slurm account |
| `<cluster-node>`, `<cluster-domain>`, `<cluster>` | HPC compute-node host names and cluster domain |
| `<workstation>` / `workstation` | host name of the workstation used for light jobs and tests |
| `cluster-shared` (file names) | environment locks exported on the HPC cluster (shared environments) |

Because the paths are placeholders, the wrapper scripts are **not runnable as-is**: substitute your own paths. The scored
commands, configurations, tool versions/commits and environment package lists are unchanged. Checksums in
`RECORDS_MANIFEST.tsv` refer to the original (unredacted) files and therefore do not match the redacted copies.
