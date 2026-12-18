#!/bin/bash
# Timing of the RT cache/NUMA changes (docs/cache_locality.md): one hydro
# step restarted from each checkpoint (tools/production/speedup.sh, the
# command of tools/hyak/scaling_test.slurm) with each binary and thread
# count, REPEATS times, on one exclusive cpu-g2 node. The repeats are
# interleaved (repeat outermost, then case, binary, threads) so that a
# drift of the node falls on every binary alike.
#
#   sbatch --export=ALL,OUT=<dir>,CASES="p128=<prob>:<ck> p256=<prob>:<ck>", \
#          BINS="main=<exe> c1a=<exe> ..." tools/hyak/cache_locality.slurm
#
# Environment:
#   OUT       output root: $OUT/<case>/<bin>/r<rep>/t<threads>/ (the run's
#             files), .log (speedup.sh), .vm (the node's /proc/vmstat NUMA,
#             THP and migration counters before and after the run)
#   CASES     name=problem_dir:checkpoint ...
#   BINS      name=executable ... (the first is the reference of the
#             byte-identity check)
#   THREADS   thread counts (default "96 192")
#   REPEATS   timed repeats (default 3)
#   EXTRA     options for every run, after speedup.sh's "--" (default
#             "--set fields_every=1": the fields of the restart step are
#             written even when it ends at no zdata1 redshift, so that the
#             byte-identity check covers them; the io timer includes them)
#   PROBE     1 (default): a repeat r0 before the timed ones, with the
#             process sampled every 10 s (AnonHugePages of smaps_rollup and
#             the pages per NUMA node of numa_maps) in .mem; r0 is excluded
#             from the timings (the sampler costs a core now and then)
# The summary: tools/hyak/cache_locality_table.py $OUT.
#SBATCH --job-name=cache-locality
#SBATCH --account=astro
#SBATCH --partition=cpu-g2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=256G
#SBATCH --exclusive
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
set -u
cd "${SLURM_SUBMIT_DIR}"
source tools/hyak/env.sh
export OMP_PLACES=cores OMP_PROC_BIND=close
ulimit -s unlimited
OUT="${OUT:?set OUT}"
CASES="${CASES:?set CASES}"
BINS="${BINS:?set BINS}"
THREADS="${THREADS:-96 192}"
REPEATS="${REPEATS:-3}"
PROBE="${PROBE:-1}"
EXTRA="${EXTRA:---set fields_every=1}"
mkdir -p "$OUT"
{
  echo "host $(hostname), job ${SLURM_JOB_ID:-}, $(date)"
  echo "OMP_PLACES=$OMP_PLACES OMP_PROC_BIND=$OMP_PROC_BIND threads '$THREADS' repeats $REPEATS"
  echo "CASES $CASES"
  echo "BINS $BINS"
  for f in enabled defrag khugepaged/defrag; do
    echo "thp $f: $(cat /sys/kernel/mm/transparent_hugepage/$f)"
  done
  echo "numa_balancing $(cat /proc/sys/kernel/numa_balancing)"
  echo "perf_event_paranoid $(cat /proc/sys/kernel/perf_event_paranoid)"
  lscpu | grep -E "Model name|^CPU\(s\)|Socket|NUMA|L3"
  numactl -H
  uptime
} | tee "$OUT/node.txt"

vmsnap() { grep -E "^(numa_|thp_|pgmigrate|compact_)" /proc/vmstat; }
sampler() {  # pid file: every 10 s, AnonHugePages and pages per node
  local pid=$1 f=$2
  while kill -0 "$pid" 2>/dev/null; do
    {
      printf "%s " "$(date +%s)"
      awk '/AnonHugePages|^Rss/ {printf "%s %s ", $1, $2}' "/proc/$pid/smaps_rollup" 2>/dev/null
      awk '{for (i = 2; i <= NF; i++) if ($i ~ /^N[0-9]+=/) {split($i, a, "="); n[a[1]] += a[2]}}
           END {for (k in n) printf "%s %d ", k, n[k]}' "/proc/$pid/numa_maps" 2>/dev/null
      echo
    } >> "$f"
    sleep 10
  done
}

first=$((PROBE ? 0 : 1))
for rep in $(seq "$first" "$REPEATS"); do
  for cs in $CASES; do
    cname="${cs%%=*}"; rest="${cs#*=}"; prob="${rest%%:*}"; ck="${rest#*:}"
    for bs in $BINS; do
      bname="${bs%%=*}"; exe="${bs#*=}"
      for t in $THREADS; do
        root="$OUT/$cname/$bname/r$rep"
        mkdir -p "$root"
        vmsnap > "$root/t$t.vm0"
        if [ "$rep" = 0 ]; then
          # speedup.sh in the background so that the sampler can follow it
          EXE="$exe" bash tools/production/speedup.sh "$prob" "$ck" "$root" "$t" -- $EXTRA > "$root/t$t.out" 2>&1 &
          sp=$!
          sleep 2
          pid=$(pgrep -n -f "$exe $prob $root/t$t " || true)
          [ -n "$pid" ] && sampler "$pid" "$root/t$t.mem" &
          wait "$sp"
        else
          EXE="$exe" bash tools/production/speedup.sh "$prob" "$ck" "$root" "$t" -- $EXTRA > "$root/t$t.out" 2>&1
        fi
        vmsnap > "$root/t$t.vm1"
        echo "$(date +%T) r$rep $cname $bname t$t: $(grep '^threads' "$root/t$t.out")"
      done
    done
  done
done

# Byte identity: every output file of every run (Log/ray.log and
# Log/hydro.log included; only timing.txt excluded) against the first
# binary's r0 (or r1) run at the first thread count
{
  b0="${BINS%%=*}"; t0="${THREADS%% *}"
  for cs in $CASES; do
    cname="${cs%%=*}"
    ref="$OUT/$cname/$b0/r$first/t$t0"
    for d in "$OUT/$cname"/*/r*/t*/; do
      d="${d%/}"
      [ "$d" = "$ref" ] && continue
      if diff -r "$ref" "$d" -x timing.txt > /dev/null; then
        echo "identical $d"
      else
        echo "DIFFERS $d"; diff -rq "$ref" "$d" -x timing.txt | head -5
      fi
    done
    echo "$cname: files compared per run $(find "$ref" -type f ! -name timing.txt | wc -l)"
  done
} | tee "$OUT/identical.txt"
python3 tools/hyak/cache_locality_table.py "$OUT" | tee "$OUT/summary.md"
echo "done $(date)"
