#!/bin/bash
# How cheap can the uniform-grid ray RT be made, and what does it lose
# (docs/rt_moments.md section 8.13; asked by the user on 2026-12-27).
#
# Siblings of an existing run with a few ray parameters changed, each on one
# whole cpu-g2 node (timing runs: not ckpt), and their comparison.
#
#   scan256   siblings of $RUNS/rtconv_N256_rays (256^3, 20 Mpc/h, the
#             configuration of tools/hyak/rt_convergence.sh) as
#             $RUNS/raycost_N256_<tag>, one per entry of CASES. An entry is
#             tag:key=val[,key=val...]; "base" as the value list changes
#             nothing (the f = 15 rerun with this binary). Default CASES: the
#             reruns of the rays and of M1 with moment_inject = 2, then one
#             knob at a time from f = 15.
#   sib512    siblings of $RUNS/reion512late (the paper's box) as
#             $RUNS/reion512late_rc_<tag>: its params.txt with only the changed
#             lines, the same ICs link, the serial solver, the checkpoints on
#             /gscratch/scrubbed through the run/restart symlink (CKROOT).
#             CKROOT=none makes no symlink: for runs with restart_every=0
#             in their CASES entry (scrubbed refused the checkpoint writes
#             on 2026-12-28 at 98 % full).
#             CASES is required.
#   stats     tools/analysis/ray_cost_stats.py on every finished run of both
#             families (login node: reads logs only).
#   cmp256    rt_convergence_cmp.py + ray_cost_table.py as a small job:
#             every finished raycost_N256_* and the closures of the series
#             against rtconv_N256_rays_f120 -> $RUNS/raycost/ana.
#
# The new runs differ from their base in the changed keys and in movie_dz = 0
# (no movie frames; MOVIE=1 keeps the base's), and are not post-processed.
# Environment: RUNS, EXE (default build/radhydro; give a frozen copy so that
# every run of a table comes from one binary), THREADS (192), CASES,
# SBATCH_ARGS_256 / SBATCH_ARGS_512, CKROOT (/gscratch/scrubbed/$USER/raycost),
# DRYRUN=1. Existing directories are never overwritten: the entry is skipped.
set -eu
RUNS="${RUNS:-/gscratch/astro/$USER/radhydro/runs}"
EXE="${EXE:-build/radhydro}"
THREADS="${THREADS:-192}"
CKROOT="${CKROOT:-/gscratch/scrubbed/$USER/raycost}"
SBATCH_ARGS_256="${SBATCH_ARGS_256:---exclusive --cpus-per-task=192 --mem=400G --time=12:00:00}"
SBATCH_ARGS_512="${SBATCH_ARGS_512:---exclusive --cpus-per-task=192 --mem=800G --time=2-00:00:00}"
DEFAULT_256="f15:base m1_inj2:rt_method=m1,moment_inject=2 \
f8:nray_max_factor=8 f4:nray_max_factor=4 f2:nray_max_factor=2 f1:nray_max_factor=1 \
f15_c12:nside_merge=1 f15_l1:ray_lside_init=1 f15_l0:ray_lside_init=0 \
f15_p0.5:ray_per_cell=0.5 f15_p0.25:ray_per_cell=0.25"
phase="${1:-}"
case "$phase" in scan256|sib512|stats|cmp256) ;; *) sed -n 2,32p "$0"; exit 2 ;; esac

submit() { if [ "${DRYRUN:-0}" = 1 ]; then echo "DRYRUN: $*"; else "$@"; fi; }

make_sib() {  # make_sib BASE DIR TAG KEYVALS SBATCH_ARGS CKDIR|none
  local base="$1" dir="$2" tag="$3" kvs="$4" sargs="$5" ck="$6" kv pat="movie_dz"
  [ -f "$base/params.txt" ] || { echo "$base/params.txt missing"; exit 1; }
  if [ -e "$dir" ]; then echo "exists, skipped: $dir"; return 0; fi
  [ "${MOVIE:-0}" = 1 ] && pat="__none__"
  if [ "$kvs" != base ]; then for kv in ${kvs//,/ }; do pat="$pat|${kv%%=*}"; done; fi
  if [ "${DRYRUN:-0}" = 1 ]; then echo "DRYRUN: $dir <- $(basename "$base") with $kvs"; return 0; fi
  mkdir -p "$dir"
  { echo "# $(basename "$base") with $kvs (tools/hyak/ray_cost.sh)"
    grep -Ev "^[[:space:]]*($pat)[[:space:]]*=" "$base/params.txt"
    [ "${MOVIE:-0}" = 1 ] || echo "movie_dz = 0"
    if [ "$kvs" != base ]; then for kv in ${kvs//,/ }; do echo "${kv%%=*} = ${kv#*=}"; done; fi
  } > "$dir/params.txt"
  # the base's ICs: the same link target
  ln -s "$(readlink -f "$base/ics")" "$dir/ics"
  if [ "$ck" != none ]; then
    mkdir -p "$ck/restart" "$dir/run"
    ln -s "$ck/restart" "$dir/run/restart"
  fi
  local jid
  jid="$(sbatch --parsable $sargs --job-name="rc_$tag" --output="$dir/slurm-%j.out" \
    --export=ALL,PROB="$dir",THREADS="$THREADS",EXE="$EXE",POST=0 tools/hyak/reion_production.slurm)"
  echo "job ${jid%%;*}: $dir"
}

case "$phase" in
scan256)
  [ -x "$EXE" ] || { echo "$EXE missing"; exit 1; }
  for c in ${CASES:-$DEFAULT_256}; do
    make_sib "$RUNS/rtconv_N256_rays" "$RUNS/raycost_N256_${c%%:*}" "${c%%:*}" "${c#*:}" "$SBATCH_ARGS_256" none
  done
  ;;
sib512)
  [ -x "$EXE" ] || { echo "$EXE missing"; exit 1; }
  [ -n "${CASES:-}" ] || { echo "sib512 needs CASES"; exit 2; }
  for c in $CASES; do
    make_sib "$RUNS/reion512late" "$RUNS/reion512late_rc_${c%%:*}" "512_${c%%:*}" "${c#*:}" "$SBATCH_ARGS_512" "$([ "$CKROOT" = none ] && echo none || echo "$CKROOT/reion512late_rc_${c%%:*}")"
  done
  ;;
stats)
  dirs=()
  for d in "$RUNS"/raycost_N256_* "$RUNS"/reion512late_rc_*; do
    [ -e "$d/run/DONE" ] && dirs+=("$d")
  done
  mkdir -p "$RUNS/raycost/ana"
  python3 tools/analysis/ray_cost_stats.py "${dirs[@]}" --tsv "$RUNS/raycost/ana/stats.tsv" | tee "$RUNS/raycost/ana/stats.txt"
  ;;
cmp256)
  out="$RUNS/raycost/ana"; mkdir -p "$out"
  g="f120:$RUNS/rtconv_N256_rays_f120"
  for d in "$RUNS"/raycost_N256_*; do
    [ -e "$d/run/DONE" ] && g="$g,$(basename "$d" | sed 's/^raycost_N256_//'):$d"
  done
  for t in f15:rays f8:rays_f8 f32:rays_f32 f64:rays_f64 M1_inject2:rays_m1_inj2 OTVET_inject2:rays_otvet_inj2 \
           M1:rays_m1 OTVET:rays_otvet cone:rays_cone screen:rays_screen; do
    d="$RUNS/rtconv_N256_${t#*:}"
    [ -e "$d/run/DONE" ] && g="$g,old_${t%%:*}:$d"
  done
  job="$out/cmp256.slurm"
  cat > "$job" <<JOB
#!/bin/bash
#SBATCH --account=astro --partition=cpu-g2 --cpus-per-task=16 --mem=128G --time=06:00:00
#SBATCH --job-name=rc_cmp256 --output=$out/cmp256-%j.out
set -u
cd "$PWD"
unset RADRAY_FFTW; source tools/hyak/env.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $out/igm8k
# the mean free path of every run (igm_stats.py; the series' own json where it exists)
for e in ${g//,/ }; do
  lab="\${e%%:*}"; d="\${e#*:}"; j="$out/igm8k/igm_\$lab.json"
  [ -s "\$j" ] && continue
  old="\$(ls $RUNS/rtconv_post/igm*/igm_\$(basename "\$d").json 2>/dev/null | head -1)"
  if [ -n "\$old" ]; then cp "\$old" "\$j"; else
    python3 tools/analysis/igm_stats.py "\$d" --nlos 8192 --nskew 256 --jobs 16 --out "\$j" > "$out/igm8k/\$lab.log" 2>&1
  fi
done
python3 tools/analysis/rt_convergence_cmp.py --runs $RUNS --out $out/cmp256.json --res '' --rayf '' --box 20 \\
  --workers 16 --group raycost=$g
python3 tools/analysis/ray_cost_stats.py \$(for d in $RUNS/raycost_N256_*; do [ -e \$d/run/DONE ] && echo \$d; done) \\
  --tsv $out/stats256.tsv > $out/stats256.txt
python3 tools/analysis/ray_cost_table.py $out/cmp256.json --group raycost --runs $RUNS --igm $out/igm8k \\
  --stats $out/stats256.tsv > $out/cmp256.txt
JOB
  submit sbatch "$job"
  ;;
esac
