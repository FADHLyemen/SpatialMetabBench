#!/bin/bash
# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
# One Compass worker (1 CPU, 1 Gurobi token): runs its chunks sequentially.
# Usage: full_worker.sh <worker_id> <plan.tsv>   (plan columns: worker dataset unit col_start col_end)
set -uo pipefail
W=$1; PLAN=$2
P=<SMB_ROOT>
E=$P/code/envs/compass; T=$P/data/processed/tool_inputs; O=$P/results/benchmark/tool_runs/compass/full
source ~/anaconda3/etc/profile.d/conda.sh; conda activate <SHARED_ENVS>/compass
module load gurobi/12.0.1
rc_all=0
awk -F'\t' -v w="$W" 'NR>1 && $1==w {print $2"\t"$3"\t"$4"\t"$5}' $PLAN | while IFS=$'\t' read ds un s e; do
  CD=$O/$ds/$un/chunks/c$(printf '%04d' $s)-$(printf '%04d' $e)
  mkdir -p $CD
  if [ -f $CD/reactions.tsv ]; then echo "skip $CD (done)"; continue; fi
  IN=$CD/compass_input_cpm.tsv
  [ -s $IN ] || python $E/prep_compass_input.py --unit-json $T/$ds/$un.json --out $IN --cols $s:$e > $CD/prep.log 2>&1
  CMD="compass --data $IN --species homo_sapiens --model RECON2_mat --num-processes 1 --lambda 0 --output-dir $CD --temp-dir $CD/_tmp"
  echo "$CMD" > $CD/command.txt
  echo "$(date -Is) start w$W $ds/$un $s:$e" >> $CD/worker.log
  /usr/bin/time -v $CMD < /dev/null > $CD/stdout.txt 2> $CD/time_v.txt
  rc=$?
  echo -e "$W\t$ds\t$un\t$s\t$e\t$rc\t$SLURM_JOB_ID.$SLURM_STEP_ID\t$(hostname)" > $CD/exit_status.tsv
  echo "$(date -Is) end rc=$rc" >> $CD/worker.log
done
