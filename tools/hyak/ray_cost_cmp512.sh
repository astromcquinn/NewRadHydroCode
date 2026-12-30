#!/bin/bash
#SBATCH -A astro -p cpu-g2 -c 28 --mem=240G --time=4:00:00 -J rc_cmp512 -o /gscratch/astro/mcquinn/radhydro/runs/raycost/logs/cmp512-%j.out
# Step 2 of the ray-cost scan (docs/rt_moments.md section 8.13): the cheap ray siblings reion512late_rc_<tag>
# (NEW, default "f4_l0 f6_l1") against the paper's Rays reference reion512late (f = 15) by the paper's data tools, as
# section 8.12 did for f = 64 ($RUNS/rayf64/ana/regen_f64.sh, of which this is a copy with the run list extended).
# The first run (rays, f = 15) is the reference of every ratio, so the cheap rays' differences come out beside the
# closure - Rays ones and beside f = 64. Everything is written under raycost/ana512; nothing into the run
# directories and nothing into the RT_closure checkout. It reads run-local scripts and data of earlier threads
# ($RUNS/inj2_suite/ana, $RUNS/reion512late_figures, $RUNS/rayf64/ana), so it runs on klone only.
set -u
cd /mmfs1/gscratch/astro/mcquinn/radhydro/worktrees/ray-cost
unset RADRAY_FFTW; source tools/hyak/env.sh
R=/gscratch/astro/mcquinn/radhydro/runs
F=$R/reion512late_figures/paper; Z=$R/reion512late_figures/paper_z570; I=$R/reion512late_igm; V=$R/paper_view
A=$R/inj2_suite/ana; Q=$A/paper_inj2; O1=$A/out512; O2=$A/out512sc
D=$R/raycost/ana512; G=$R/rayf64/ana; NEW="${NEW:-f4_l0 f6_l1}"
PY=/gscratch/astro/mcquinn/sw/conda-envs/radray/bin/python3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p $D/igm $D/taueff $D/suite
steps() { for d in $1/run/step_[0-9][0-9][0-9][0-9]; do [ -s $d/fHI.bin ] || continue
  awk -F= -v s=${d##*_} -v zm=$2 '$1 ~ /^ *redshift *$/ && $2 + 0 <= zm {print s + 0}' $d/stats.txt; done | paste -sd,; }
for t in $NEW; do N=reion512late_rc_$t
  [ -f $R/$N/run/DONE ] || { echo "$N is not DONE"; exit 1; }
  STEPS=$(steps $R/$N 7.1); TSTEPS=$(steps $R/$N 6.3)
  echo "$t cube steps: $STEPS (tau_eff: $TSTEPS); reference: $(steps $R/reion512late 7.1)"; date
  [ -s $D/igm/igm_$N.json ] || python3 tools/analysis/igm_stats.py $R/$N --steps $STEPS --nlos 8192 --nskew 8192 --jobs 4 --out $D/igm/igm_$N.json > $D/igm/igm_$N.log 2>&1 &
  [ -s $D/taueff/igm_taueff_$N.json ] || python3 tools/analysis/igm_stats.py $R/$N --steps $TSTEPS --zmin 4.9 --zmax 6.3 --nskew 8192 --taueff 50 --lya-only \
    --jobs 3 --seed 1 --out $D/taueff/igm_taueff_$N.json > $D/taueff/$N.log 2>&1 &
done
NAMES=(reion512late reion512late_m1_fc reion512late_otvet_ga01_fc reion512late_otvet_split reion512late_otvet_screen_fc reion512late_otvet_conenb_fc reion512late_caseA reion512late_f64 $(for t in $NEW; do echo reion512late_rc_$t; done))
LABELS=(rays M1 OTVET split screen cone rays_A+RR rays_f64 $(for t in $NEW; do echo rays_$t; done))
tj=($F/taueff/igm_taueff_reion512late.json $O1/taueff/igm_taueff_reion512late_m1_fc.json $O1/taueff/igm_taueff_reion512late_otvet_ga01_fc.json
    $Z/taueff/igm_taueff_reion512late_otvet_split.json $O2/taueff/igm_taueff_reion512late_otvet_screen_fc.json
    $O2/taueff/igm_taueff_reion512late_otvet_conenb_fc.json $F/taueff/igm_taueff_reion512late_caseA.json $G/taueff/igm_taueff_reion512late_f64.json $(for t in $NEW; do echo $D/taueff/igm_taueff_reion512late_rc_$t.json; done))
ij=($I/igm_reion512late.json $O1/igm/igm_reion512late_m1_fc.json $O1/igm/igm_reion512late_otvet_ga01_fc.json
    $Z/igm/igm_reion512late_otvet_split.json $O2/igm/igm_reion512late_otvet_screen_fc.json
    $O2/igm/igm_reion512late_otvet_conenb_fc.json $I/igm_reion512late_caseA.json $G/igm/igm_reion512late_f64.json $(for t in $NEW; do echo $D/igm/igm_reion512late_rc_$t.json; done))
S=""; L=""; L2=""; L3=""
for i in ${!NAMES[@]}; do n=${NAMES[$i]}
  if [ $n = reion512late_otvet_split ]; then rd=$V/$n/run; else rd=$R/$n/run; fi
  [ -f $rd/DONE ] || { echo "$n is not DONE"; exit 1; }
  S="$S $rd:${LABELS[$i]}"; L="$L ${tj[$i]}:${LABELS[$i]}"; L2="$L2 ${LABELS[$i]}:${ij[$i]}"; L3="$L3 ${ij[$i]}:${LABELS[$i]}"
done
echo "S = $S"
python3 $A/history.py $S --pairs=$(for t in $NEW; do printf "rays_%s:rays," $t; done)rays_f64:rays,M1:rays,OTVET:rays,split:rays,screen:rays,cone:rays,rays_A+RR:rays > $D/history_shift.txt 2>&1 &
python3 tools/analysis/rt_suite_figures.py $S --outdir $D/suite --xv 0.5,0.8,0.97 --xv-gamma 0.5,0.8,0.97,1.0; echo "suite exit $?"
$PY $F/gamma_pdf.py $D/suite; echo "gamma_pdf exit $?"
wait; date
python3 tools/analysis/taueff_plot.py $L --outdir $D/taueff/fig; echo "taueff_plot exit $?"
for n in "" --norm; do python3 tools/analysis/taueff_z.py $n --full $D/taueff/fig/taueff.txt --outdir $D/taueff/fig_z $L2; done
python3 tools/analysis/igm_plot.py $L3 --out $D/igm.png > $D/igm_plot.log 2>&1; echo "igm_plot exit $?"
python3 $A/tables.py --suite $D/suite --igm $D/igm.txt --taueff $D/taueff/fig/taueff.txt > $D/tables.txt 2>&1; echo "tables exit $?"
cat $D/suite/panels.txt
for f in $D/igm/*.log $D/taueff/*.log ; do echo "== $f"; tail -n 2 $f | cut -c1-200; done
date; echo done
