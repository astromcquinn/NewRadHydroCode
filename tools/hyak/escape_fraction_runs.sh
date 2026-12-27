#!/bin/bash
# The 128^3 refined runs of docs/absorbers_closures.md section 8: is the
# refined M1's higher Gamma and mean free path an escape fraction?
#
# Every run is one of the two budget runs behind the paper's section 3.3
# (budget128_z5_rays, budget128_z5_m1: 128^3 gas, 256^3 particles, 10 Mpc/h,
# two levels above 8 and 64 rho-bar, the sink at 3000 rho-bar, f_esc = 0.2,
# moment_inject = 1, moment_level_subcycle = 1) with rt_absorb_diag = 1, no
# movie, and the changes named here. Nothing existing is touched: a run
# directory that exists is refused.
#
# usage: escape_fraction_runs.sh NAME BASE [key=value ...]
#   NAME  the run is $RUNS/esc128_NAME
#   BASE  rays | m1
# Environment: EXE (default build-amrex/radhydro of this checkout), PART
# (cpu-g2), TLIM (0-04:00:00), RANKS x THREADS (24 x 8), DEPEND (an sbatch
# --dependency value), DRYRUN=1.
set -eu
RUNS=${RUNS:-/gscratch/astro/$USER/radhydro/runs}
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXE=${EXE:-$REPO/build-amrex/radhydro}
name=$1; base=$2; shift 2
case "$base" in
  rays) src=$RUNS/budget128_z5_rays ;;
  m1)   src=$RUNS/budget128_z5_m1 ;;
  *) echo "BASE must be rays or m1"; exit 2 ;;
esac
d=$RUNS/esc128_$name
[ -e "$d" ] && { echo "exists: $d"; exit 1; }
[ -x "$EXE" ] || { echo "$EXE missing"; exit 1; }
p=$(mktemp)
{ echo "# esc128_$name: $(basename $src) with rt_absorb_diag=1 movie_dz=0 $* (tools/hyak/escape_fraction_runs.sh)"
  grep -Ev '^[[:space:]]*(movie_dz|movie_fields|movie_slab)[[:space:]]*=' "$src/params.txt"
  echo "movie_dz = 0"
  echo "rt_absorb_diag = 1"; } > "$p"
for kv in "$@"; do k=${kv%%=*}; v=${kv#*=}
  if grep -qE "^$k[[:space:]]*=" "$p"; then sed -i -E "s|^$k[[:space:]]*=.*|$k = $v|" "$p"; else echo "$k = $v" >> "$p"; fi
done
if [ "${DRYRUN:-0}" = 1 ]; then cat "$p"; rm -f "$p"; exit 0; fi
mkdir -p "$d/run"
mv "$p" "$d/params.txt"; chmod 644 "$d/params.txt"
ln -s "$(readlink -f "$src/ics")" "$d/ics"
R=${RANKS:-24}; T=${THREADS:-8}
cd "$REPO"
sbatch ${DEPEND:+--dependency=$DEPEND} -A astro -p ${PART:-cpu-g2} --nodes=1 --ntasks=$R --cpus-per-task=$T \
  --mem=${MEM:-300G} --time=${TLIM:-0-04:00:00} --job-name=esc_$name --output="$d/slurm-%j.out" \
  --export=ALL,EXTRA=,PROB="$d",EXE="$EXE",NODES=1,POST=0 tools/hyak/reion_production.slurm
