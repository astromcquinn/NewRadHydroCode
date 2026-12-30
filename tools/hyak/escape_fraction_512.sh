#!/bin/bash
# The 512^3 refined M1 run (40 Mpc/h, two levels) with rt_absorb_diag = 1
# (docs/absorbers_closures.md section 8.6): the parameters of
# reion512late_amr_m1_f13, every output kept, plus the diagnostic. Nothing
# existing is touched: a run directory that exists is refused.
#
# Two nodes: the run needs ~1.6 TB, more than one cpu-g2 node has.
#
# usage: escape_fraction_512.sh NAME [key=value ...]     -> $RUNS/NAME
# Runs as a chain of LEGS jobs on a preemptible partition, each resuming from
# the last checkpoint; the legs left over exit at once when run/DONE exists.
# Environment: EXE, NODES (2; 24 ranks x 8 threads each), PART (ckpt-g2),
# TLIM (0-05:00:00), LEGS (10), DEPEND (--dependency of the first leg),
# DRYRUN=1.
set -eu
RUNS=${RUNS:-/gscratch/astro/$USER/radhydro/runs}
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXE=${EXE:-$REPO/build-amrex/radhydro}
name=$1; shift
src=$RUNS/reion512late_amr_m1_f13
d=$RUNS/$name
[ -e "$d" ] && { echo "exists: $d"; exit 1; }
[ -x "$EXE" ] || { echo "$EXE missing"; exit 1; }
p=$(mktemp)
{ echo "# $name: reion512late_amr_m1_f13 with rt_absorb_diag=1 $* (tools/hyak/escape_fraction_512.sh)"
  cat "$src/params.txt"
  echo "rt_absorb_diag = 1"; } > "$p"
for kv in "$@"; do k=${kv%%=*}; v=${kv#*=}
  if grep -qE "^$k[[:space:]]*=" "$p"; then sed -i -E "s|^$k[[:space:]]*=.*|$k = $v|" "$p"; else echo "$k = $v" >> "$p"; fi
done
if [ "${DRYRUN:-0}" = 1 ]; then diff "$src/params.txt" "$p" || true; rm -f "$p"; exit 0; fi
mkdir -p "$d/run"
mv "$p" "$d/params.txt"; chmod 644 "$d/params.txt"
ln -s "$(readlink -f "$src/ics")" "$d/ics"
n=${NODES:-2}
dep=${DEPEND:-}
cd "$REPO"
for leg in $(seq "${LEGS:-10}"); do
  j=$(sbatch --parsable ${dep:+--dependency=$dep} --exclusive -A astro -p "${PART:-ckpt-g2}" --nodes="$n" \
    --ntasks=$((24 * n)) --ntasks-per-node=24 --cpus-per-task=8 --mem="${MEM:-700G}" --time="${TLIM:-0-05:00:00}" \
    --job-name="$name" --output="$d/slurm-%j.out" \
    --export=ALL,EXTRA=,PROB="$d",EXE="$EXE",POST=sbatch tools/hyak/reion_production.slurm)
  echo "leg $leg: $j"
  dep=afterany:$j
done
