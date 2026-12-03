#!/bin/bash
# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
# Assemble SpatialMetabBench/ from the staged package, collect adapter records, build the data manifest, create a clean venv
# with the pinned dependencies (PyPI wheels, OpenBLAS), run the test suite (+ canonical MKL env if pytest available), execute
# the tutorial, dry-run both Snakefiles, git init + tag v0.1.0, build release assets. Writes only inside $R (project root).
set -eo pipefail
R=$1; SMB=$R/SpatialMetabBench; W=$(pwd)
export PYTHONHASHSEED=20261122 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
SMBPY=<CONDA_ENVS>/smb-py/bin
test -d $SMB/example_bundle/desi_visium_godfrey2025 || { echo "bundle missing"; exit 2; }
test ! -e $SMB/.git || { echo "git repo already exists; refusing"; exit 3; }
echo "== 1 unpack package"; tar -xzf pkg.tar.gz -C $SMB
cp $SMB/example_bundle_PROVENANCE.md $SMB/example_bundle/desi_visium_godfrey2025/PROVENANCE.md && rm $SMB/example_bundle_PROVENANCE.md
(cd $SMB/example_bundle/desi_visium_godfrey2025 && grep -q PROVENANCE.md SHA256SUMS || sha256sum PROVENANCE.md >> SHA256SUMS)
echo "== 2 adapter records + data manifest"
$SMBPY/python $SMB/tools/build_bundle/collect_adapter_records.py $R $SMB/adapters
$SMBPY/python $SMB/tools/build_bundle/build_data_manifest.py $R $SMB/data_manifest.tsv
echo "== 3 venv"
$SMBPY/python -m venv $SMB/.venv
. $SMB/.venv/bin/activate
pip install -q --upgrade pip
pip install -q -e "$SMB[test,adapters,tutorial]" > $W/pip_install.log 2>&1 || { tail -30 $W/pip_install.log; exit 4; }
pip freeze > $W/pip_freeze.txt
python -c "import numpy, scipy, threadpoolctl; print('venv numpy', numpy.__version__, 'scipy', scipy.__version__, [(d['internal_api'], d.get('version')) for d in threadpoolctl.threadpool_info()])" 2>/dev/null || \
python -c "import numpy, scipy; print('venv numpy', numpy.__version__, 'scipy', scipy.__version__); numpy.show_config()" | head -30
echo "== 4 pytest (venv, PyPI wheels)"
cd $SMB; rm -rf tests/_results
/usr/bin/time -v python -m pytest -v tests -p no:cacheprovider --junitxml=$W/pytest_venv_junit.xml > $W/pytest_venv.log 2> $W/pytest_venv.time || { tail -40 $W/pytest_venv.log; exit 5; }
tail -3 $W/pytest_venv.log; grep -E "Maximum resident|Elapsed|User time|System time" $W/pytest_venv.time
mkdir -p $W/venv_results && cp tests/_results/*.tsv $W/venv_results/
deactivate
echo "== 4b reproduction tests in the canonical MKL env (smb-py), if pytest is available"
if $SMBPY/python -c "import pytest" 2>/dev/null; then
  rm -rf tests/_results
  PYTHONPATH=$SMB/src /usr/bin/time -v $SMBPY/python -m pytest -v tests/test_reproduce_canonical.py tests/test_baselines.py tests/test_metrics.py -p no:cacheprovider --junitxml=$W/pytest_mkl_junit.xml > $W/pytest_mkl.log 2> $W/pytest_mkl.time || tail -30 $W/pytest_mkl.log
  tail -3 $W/pytest_mkl.log; mkdir -p $W/mkl_results && cp tests/_results/*.tsv $W/mkl_results/ || true
else echo "smb-py has no pytest; MKL run skipped" | tee $W/pytest_mkl.log; fi
rm -rf tests/_results
echo "== 5 tutorial"
. $SMB/.venv/bin/activate
cd $SMB/tutorial && /usr/bin/time -v python build_tutorial.py > $W/tutorial.log 2> $W/tutorial.time || { tail -40 $W/tutorial.log; exit 6; }
tail -2 $W/tutorial.log; grep -E "Maximum resident|Elapsed" $W/tutorial.time
rm -rf $SMB/tutorial/tutorial_outputs
deactivate
echo "== 6 snakemake dry runs"
cd $SMB && $SMBPY/snakemake -n -c 1 --nolock > $W/smb_snakemake_dryrun.txt 2>&1; tail -12 $W/smb_snakemake_dryrun.txt
cd $R/code && $SMBPY/snakemake controls_all -n --nolock > $W/canonical_snakemake_dryrun.txt 2>&1 || true; tail -3 $W/canonical_snakemake_dryrun.txt
$SMBPY/snakemake --list-rules --nolock 2>&1 | wc -l
echo "== 7 test reports into the repo"
cd $SMB; mkdir -p test_reports/v0.1.0
cp $W/pytest_venv.log $W/pytest_venv_junit.xml $W/pip_freeze.txt test_reports/v0.1.0/
cp $W/venv_results/reproduction_detail.tsv test_reports/v0.1.0/reproduction_detail_venv_openblas.tsv
[ -f $W/mkl_results/reproduction_detail.tsv ] && cp $W/mkl_results/reproduction_detail.tsv test_reports/v0.1.0/reproduction_detail_canonical_mkl.tsv || true
[ -f $W/pytest_mkl_junit.xml ] && cp $W/pytest_mkl.log $W/pytest_mkl_junit.xml test_reports/v0.1.0/ || true
grep -E "Maximum resident|Elapsed|User time|System time" $W/pytest_venv.time $W/tutorial.time > test_reports/v0.1.0/resources.txt || true
echo "== 8 git"
cat > .gitignore <<'GI'
.venv/
dist/
__pycache__/
*.egg-info/
tests/_results/
tutorial/tutorial_outputs/
example_bundle/*/*
!example_bundle/*/bundle.json
!example_bundle/*/SHA256SUMS
!example_bundle/*/PROVENANCE.md
GI
git init -q -b main
git config user.name "SpatialMetabBench build"; git config user.email "build@spatialmetabbench.invalid"
git add -A
git commit -q -m "SpatialMetabBench 0.1.0: public benchmarking interface for benchmark-v2.0 (package, adapters, example bundle metadata, tutorial, tests)"
git tag -a v0.1.0 -m "SpatialMetabBench 0.1.0 (benchmark-v2.0 statistics)"
git log --oneline | head -3; git ls-files | wc -l; git ls-files | grep -c example_bundle || true
echo "== 9 release assets"
mkdir -p dist
git archive --format=zip --prefix=SpatialMetabBench-0.1.0/ -o dist/SpatialMetabBench-0.1.0-src.zip v0.1.0
tar -czf dist/smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz -C example_bundle desi_visium_godfrey2025
(cd dist && sha256sum *.zip *.tar.gz > SHA256SUMS)
ls -la dist; cat dist/SHA256SUMS
cp README.md tutorial/tutorial.ipynb tutorial/tutorial.html dist/SpatialMetabBench-0.1.0-src.zip test_reports/v0.1.0/* $W/ 2>/dev/null || true
cp $SMB/data_manifest.tsv $SMB/adapters/RECORDED_COMMANDS.md $W/
du -sh $SMB --exclude=.venv; du -sh $SMB/example_bundle $SMB/.venv
