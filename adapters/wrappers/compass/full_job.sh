#!/bin/bash
# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
# Full-run Slurm job: launches one single-CPU srun step per worker in plan.tsv, then merges per unit.
set -uo pipefail
PLAN_IN=${1:?plan}
P=<SMB_ROOT>
E=$P/code/envs/compass; O=$P/results/benchmark/tool_runs/compass/full
mkdir -p $O/_jobs
PLAN=$O/_jobs/plan_$SLURM_JOB_ID.tsv; cp $PLAN_IN $PLAN
echo "$(date -Is) full job $SLURM_JOB_ID ntasks=$SLURM_NTASKS nodes=$SLURM_JOB_NODELIST plan=$PLAN" >> $P/logs/step3_compass.log
pids=()
for W in $(awk -F'\t' 'NR>1{print $1}' $PLAN | sort -n -u); do
  srun -n1 -c1 --exact --mem-per-cpu=2G --job-name="w$W" bash $E/full_worker.sh $W $PLAN > $O/_jobs/w${W}_$SLURM_JOB_ID.log 2>&1 &
  pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
source ~/anaconda3/etc/profile.d/conda.sh; conda activate <SHARED_ENVS>/compass
python $E/merge_units.py $PLAN | tee $O/_jobs/merge_$SLURM_JOB_ID.log
sleep 5
sacct -j $SLURM_JOB_ID --format=JobID,JobName%20,State,Start,End,ElapsedRaw,TotalCPU,NCPUS,MaxRSS,ExitCode,NodeList%20 -P > $O/_jobs/sacct_$SLURM_JOB_ID.tsv
cp $O/_jobs/sacct_$SLURM_JOB_ID.tsv $O/_jobs/merge_$SLURM_JOB_ID.log . 2>/dev/null || true
echo "$(date -Is) full job $SLURM_JOB_ID done rc=$rc" >> $P/logs/step3_compass.log
exit 0
