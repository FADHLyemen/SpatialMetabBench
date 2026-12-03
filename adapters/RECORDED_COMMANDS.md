# Recorded full-run commands (desi_visium_godfrey2025, first logged unit per tool; paths redacted)

## compass (51 logged full-run rows for desi_visium_godfrey2025)

```
compass --data $SMB_ROOT/results/benchmark/tool_runs/compass/full/desi_visium_godfrey2025/BC_515_Section_1/chunks/c0000-0023/compass_input_cpm.tsv --species homo_sapiens --model RECON2_mat --num-processes 1 --lambda 0 --output-dir $SMB_ROOT/results/benchmark/tool_runs/compass/full/desi_visium_godfrey2025/BC_515_Section_1/chunks/c0000-0023 --temp-dir $SMB_ROOT/results/benchmark/tool_runs/compass/full/desi_visium_godfrey2025/BC_515_Section_1/chunks/c0000-0023/_tmp
```

## scfea (7 logged full-run rows for desi_visium_godfrey2025)

```
python $SMB_ROOT/code/benchmark/tool_runs/scfea/scfea_seeded.py 20261122 $ENVS/scfea/share/scFEA-src/src/scFEA.py --data_dir $ENVS/scfea/share/scFEA-src/data --input_dir /tmp/<user>.66755456/input --test_file expr.csv --moduleGene_file module_gene_m168.csv --stoichiometry_matrix cmMat_c70_m168.csv --cName_file cName_c70_m168.csv --sc_imputation True --res_dir output --output_flux_file output/flux.csv --output_balance_file output/balance.csv --train_epoch 100
```

## metaflux (7 logged full-run rows for desi_visium_godfrey2025)

```
Rscript $SMB_ROOT/code/envs/metaflux/run_metaflux_bulk.R $SMB_ROOT/data/processed/tool_inputs desi_visium_godfrey2025 BC_515_Section_1 human spots $SMB_ROOT/results/benchmark/tool_runs/metaflux/full/desi_visium_godfrey2025/BC_515_Section_1
```

## sccellfie (7 logged full-run rows for desi_visium_godfrey2025)

```
python $SMB_ROOT/code/envs/sccellfie/run_sccellfie.py $SMB_ROOT/data/processed/tool_inputs/desi_visium_godfrey2025/BC_515_Section_1.h5ad human spots $SMB_ROOT/results/benchmark/tool_runs/sccellfie/full/desi_visium_godfrey2025/BC_515_Section_1 BC_515_Section_1 $SMB_ROOT/data/processed/reference/metabolite_ids/sources/tools/earmingol_scCellFie/task_data
```

## mebocost (7 logged full-run rows for desi_visium_godfrey2025)

```
python $SMB_ROOT/code/identify/tool_runs/run_mebocost.py --h5ad $SMB_ROOT/data/processed/tool_inputs/desi_visium_godfrey2025/BC_515_Section_1.h5ad --species human --unit BC_515_Section_1 --conf $ENVS/mebocost/src/MEBOCOST/mebocost.abs.conf --out $SMB_ROOT/results/benchmark/tool_runs/mebocost/full/desi_visium_godfrey2025/BC_515_Section_1 --seed 20261122
```

## mgfea (7 logged full-run rows for desi_visium_godfrey2025)

```
TMPDIR=<node-local> MGFEA_KEEP_MODEL=0 python $SMB_ROOT/code/benchmark/tool_runs/mgfea/run_mgfea.py $SMB_ROOT/data/processed/tool_inputs/desi_visium_godfrey2025/LC_170.h5ad human $SMB_ROOT/results/benchmark/tool_runs/mgfea/full/desi_visium_godfrey2025/LC_170 20261122 spots
```

## gaze (7 logged full-run rows for desi_visium_godfrey2025)

```
python $SMB_ROOT/code/identify/tool_runs/run_gaze.py --h5ad $SMB_ROOT/data/processed/tool_inputs/desi_visium_godfrey2025/BC_515_Section_1.h5ad --species human --unit BC_515_Section_1 --release $ENVS/gaze/src/gaze-reproducibility/reproducibility --out $SMB_ROOT/results/benchmark/tool_runs/gaze/full/desi_visium_godfrey2025/BC_515_Section_1 --threads 1 --seed 20261122
```

