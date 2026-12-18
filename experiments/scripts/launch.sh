#!/bin/bash
# launch.sh -- timed runs of experiments/PROTOCOL_TIMED_RUN.md (pilot and main run): one control.py --blocked per core with the
# worker rule 4:8 and block transfers between the cores, sentinel instances always those of the benchmark.
# Usage (on server, project root):
#   experiments/scripts/launch.sh OUTDIR TASKDIR INSTDIR "EXTRA_OPTIONS" CORE[:BASELINE] ...
#   pilot:    experiments/scripts/launch.sh experiments/results/pilot experiments/pilot/config experiments/pilot/instances \
#               "--sentinel-every 600 --sentinel-tol 0.10" 47 44 41 38
#   main run: experiments/scripts/launch.sh experiments/results/timed experiments/config experiments/instances "--sentinel-tol TOL" \
#               47:B47 44:B44 41:B41 38:B38
# BASELINE is one value, or b1/b2/b3/b4 (per-n baselines, n = cores of this run in a window, PROTOCOL_TIMED_RUN). A core given
# without a baseline takes the median of five sentinels in its first window (pilot only).
# Refuses to start while an untimed job of this study is alive or OUTDIR/c<core>/out.jsonl already exists.
D=$WORK; cd $D/proj
OUTDIR=$1; TD=$2; INST=$3; EXTRA=$4; shift 4
export PATH=$D/env/bin:$PATH ENUM_GMP_PREFIX=$D/env ENUM_CDD_PREFIX=$D/env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export DPB_INST=$INST DPB_SENTINEL_INST=experiments/instances
P=experiments/results/untimed.pgids
if [ -f $P ]; then
  for g in $(grep -E '^[0-9]+$' $P); do
    if pgrep -g "$g" > /dev/null 2>&1; then echo "untimed process group $g is alive: finish or stop it first" >&2; exit 1; fi
  done
fi
[ $# -gt 0 ] || { echo "usage: launch.sh OUTDIR TASKDIR INSTDIR EXTRA CORE[:BASELINE] ..." >&2; exit 1; }
for CB in "$@"; do C=${CB%%:*}
  [ -f $TD/tasks_c$C.jsonl ] || { echo "no task list for core $C" >&2; exit 1; }
  [ -e $OUTDIR/c$C/out.jsonl ] && { echo "$OUTDIR/c$C/out.jsonl exists: not started" >&2; exit 1; }
done
PEERS=$(for CB in "$@"; do echo -n "${CB%%:*},"; done); PEERS=${PEERS%,}
i=0
for CB in "$@"; do
  C=${CB%%:*}; O=$OUTDIR/c$C; mkdir -p $O
  if [ "$CB" != "$C" ]; then B=${CB##*:}
    case $B in
      */*/*/*) IFS=/ read b1 b2 b3 b4 <<< "$B"
               echo "{\"sentinel\": $b4, \"by_n\": {\"1\": $b1, \"2\": $b2, \"3\": $b3, \"4\": $b4}, \"source\": \"PROTOCOL_TIMED_RUN pilot phase B, core $C, per n\"}" > $O/sentinel_baseline.json;;
      *) echo "{\"sentinel\": $B, \"source\": \"PROTOCOL_TIMED_RUN pilot phase B, core $C\"}" > $O/sentinel_baseline.json;;
    esac
  fi
  sleep $((5 * i)); i=$((i + 1))
  setsid nohup python3 -I experiments/scripts/control.py --tasks $TD/tasks_c$C.jsonl \
    --out $O/out.jsonl --core $C --log $O/control.log --scip-json $INST/scip_X.json $INST/scip_T.json \
    --untimed-pgids $P --idle-cpu 4 --busy-cpu 8 --idle-secs 60 --ignore-gpu --blocked \
    --worker-rule 4:8 --steal-peers $PEERS $EXTRA \
    > $O/stdout.log 2>&1 < /dev/null &
  echo "core $C: controller pid $! ($(date '+%Y-%m-%d %H:%M:%S'))"
done
