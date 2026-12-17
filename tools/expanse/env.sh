# Environment for building and running NewRadHydroCode on SDSC Expanse
# (ACCESS). The counterpart of tools/hyak/env.sh; docs/expanse.md.
#
#   export RADRAY_PROJECT=<allocation>      # e.g. the ACCESS project id
#   source tools/expanse/env.sh
#
# Loads the CPU software stack (gcc + OpenMPI; the versions are the module
# defaults unless EXPANSE_MODULES names them) and points CMake at the FFTW
# and Python built by tools/expanse/setup_sw.sh.
#
# NOT YET RUN ON EXPANSE (written 2026-12-11 on klone from the user guide):
# check the module names with `module spider gcc openmpi` at the first login.

case $- in *u*) _radray_u=1; set +u ;; *) _radray_u=0 ;; esac

# Software goes to the project space on Lustre: home is 100 GB and jobs must
# not run from it; scratch is purged 90 days after a file's creation.
if [ -z "${RADRAY_SW:-}" ]; then
  if [ -n "${RADRAY_PROJECT:-}" ]; then
    RADRAY_SW="/expanse/lustre/projects/$RADRAY_PROJECT/$USER/sw"
  else
    echo "tools/expanse/env.sh: set RADRAY_PROJECT (the allocation) or RADRAY_SW" >&2
    [ "$_radray_u" = 1 ] && set -u
    unset _radray_u
    return 1 2>/dev/null || exit 1
  fi
fi
RADRAY_FFTW="${RADRAY_FFTW:-$RADRAY_SW/fftw-3.3.10-float-omp}"
RADRAY_CONDA="${RADRAY_CONDA:-$RADRAY_SW/miniforge3}"
RADRAY_CONDA_ENV="${RADRAY_CONDA_ENV:-$RADRAY_SW/conda-envs/radray}"
export RADRAY_SW RADRAY_FFTW RADRAY_CONDA RADRAY_CONDA_ENV

command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
module purge
# cpu: the CPU software tree; slurm: sbatch/srun; sdsc: expanse-client.
# The guide gives no versions beyond "most applications are built with
# gcc/10.2.0" (C++17 is complete there; the code needs nothing newer).
module load ${EXPANSE_MODULES:-cpu slurm sdsc gcc openmpi}
_radray_gcc_bin="$(dirname "$(command -v gcc)")"

# Python (numpy, matplotlib, healpy) and CMake from a Miniforge env; its
# compilers, if any package pulls them in, must not replace the module's
# (the klone lesson, tools/hyak/env.sh).
if [ -f "$RADRAY_CONDA/etc/profile.d/conda.sh" ]; then
  export CONDA_PKGS_DIRS="$RADRAY_SW/conda-pkgs"
  declare -F conda >/dev/null || source "$RADRAY_CONDA/etc/profile.d/conda.sh"
  [ -d "$RADRAY_CONDA_ENV" ] && conda activate "$RADRAY_CONDA_ENV"
fi
export CC="$_radray_gcc_bin/gcc" CXX="$_radray_gcc_bin/g++" FC="$_radray_gcc_bin/gfortran"
unset _radray_gcc_bin

export CMAKE_PREFIX_PATH="$RADRAY_FFTW${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
export FFTW_INC="$RADRAY_FFTW/include"
export FFTW_LIB="-L$RADRAY_FFTW/lib -lfftw3f"

# The same helpers as tools/hyak/env.sh, so that job scripts read alike.
radray_module_load() {
  case $- in *u*) _rml_u=1; set +u ;; *) _rml_u=0 ;; esac
  module load "$@"
  _rml_rc=$?
  [ "${CC:-}" = mpiCC ] && export CC=mpicc
  [ "$_rml_u" = 1 ] && set -u
  unset _rml_u
  return $_rml_rc
}
# UCX eager threshold: measured on klone only (docs/stage_e_hydro.md section
# 5). Off here until the same scaling test has been run on Expanse
# (RADRAY_UCX_EAGER=1 turns it on).
radray_ucx_eager() {
  if [ "${RADRAY_UCX_EAGER:-0}" != 0 ]; then
    export UCX_RNDV_THRESH="${RADRAY_UCX_RNDV_THRESH:-8m}" UCX_ZCOPY_THRESH=inf
  fi
}

[ "$_radray_u" = 1 ] && set -u
unset _radray_u
