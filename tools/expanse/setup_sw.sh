#!/bin/bash
# One-off software setup on SDSC Expanse: FFTW (float with OpenMP, double),
# a Miniforge Python/CMake env, AMReX 26.10, then the code and its amrex
# test labels. Submit from the repository root:
#
#   export RADRAY_PROJECT=<allocation>
#   sbatch -A $RADRAY_PROJECT --export=ALL tools/expanse/setup_sw.sh
#
# Compute nodes need outbound network for the downloads; if they have none,
# run the three download lines (marked DOWNLOAD) on a login node first: they
# are skipped when the files exist.
#
# NOT YET RUN ON EXPANSE (docs/expanse.md).
#
#SBATCH --job-name=radray-setup
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --constraint=lustre
#SBATCH --time=03:00:00
#SBATCH --output=%x-%j.out
set -euo pipefail
src="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
source "$src/tools/expanse/env.sh"
ncpu="${SLURM_CPUS_PER_TASK:-4}"
bld="${1:-$src/build-amrex}"
mkdir -p "$RADRAY_SW/src"
cd "$RADRAY_SW/src"
gcc --version | head -1; mpicxx --version | head -1

# --- FFTW 3.3.10 ------------------------------------------------------------
# SSE2 codelets only, as on klone: FFTW_ESTIMATE plans differ in the last
# bits with the SIMD set, and only the SSE2 build reproduces the stored
# references (docs/cluster.md section 2).
FFTW_DOUBLE="${FFTW_DOUBLE:-$RADRAY_SW/fftw-3.3.10-double}"
[ -f fftw-3.3.10.tar.gz ] || curl -fsSLO https://www.fftw.org/fftw-3.3.10.tar.gz   # DOWNLOAD
build_fftw() {   # prefix, extra configure flags
  local prefix="$1"; shift
  rm -rf fftw-build && mkdir fftw-build && tar xzf fftw-3.3.10.tar.gz -C fftw-build --strip-components=1
  ( cd fftw-build && ./configure --prefix="$prefix" --enable-sse2 --enable-openmp "$@" CC=gcc CFLAGS="-O2" \
    && make -j"$ncpu" && make install )
  rm -rf fftw-build
}
[ -f "$RADRAY_FFTW/lib/libfftw3f_omp.a" ] || build_fftw "$RADRAY_FFTW" --enable-float
[ -f "$FFTW_DOUBLE/lib/pkgconfig/fftw3.pc" ] || build_fftw "$FFTW_DOUBLE"

# --- Python + CMake ----------------------------------------------------------
if [ ! -x "$RADRAY_CONDA/bin/conda" ]; then
  [ -f Miniforge3-Linux-x86_64.sh ] || \
    curl -fsSLO https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh   # DOWNLOAD
  bash Miniforge3-Linux-x86_64.sh -b -p "$RADRAY_CONDA"
fi
export CONDA_PKGS_DIRS="$RADRAY_SW/conda-pkgs"
if [ ! -x "$RADRAY_CONDA_ENV/bin/cmake" ]; then
  "$RADRAY_CONDA/bin/conda" create -y -p "$RADRAY_CONDA_ENV" -c conda-forge --override-channels \
      python=3.12 numpy matplotlib scipy healpy cmake ffmpeg
fi
source "$src/tools/expanse/env.sh"   # now activates the env
cmake --version | head -1

# --- AMReX 26.10 (the options of tools/hyak/build_amrex.sh) -------------------
AMREX_DIR="${AMREX_DIR:-$RADRAY_SW/amrex-26.10-mlmg}"
export PKG_CONFIG_PATH="$RADRAY_FFTW/lib/pkgconfig:$FFTW_DOUBLE/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
if [ ! -f "$AMREX_DIR/lib/cmake/AMReX/AMReXConfig.cmake" ]; then
  [ -d amrex ] || git clone --branch 26.10 --depth 1 https://github.com/AMReX-Codes/amrex.git amrex   # DOWNLOAD
  cmake -S amrex -B build-amrex-mlmg -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$AMREX_DIR" -DAMReX_SPACEDIM=3 -DAMReX_MPI=ON -DAMReX_OMP=ON \
    -DAMReX_PARTICLES=ON -DAMReX_PARTICLES_PRECISION=SINGLE -DAMReX_FORTRAN=OFF -DAMReX_FASTMATH=OFF \
    -DAMReX_LINEAR_SOLVERS=ON -DAMReX_PROBINIT=OFF -DAMReX_AMRLEVEL=OFF -DAMReX_FFT=ON \
    -DAMReX_FFTW_IGNORE_OMP=ON
  cmake --build build-amrex-mlmg -j "$ncpu"
  cmake --install build-amrex-mlmg
fi

# --- the code ----------------------------------------------------------------
# srun --mpi=pmi2 is the launcher of the guide's MPI example; if the OpenMPI
# module was built with PMIx instead, set RADRAY_MPIEXEC_FLAGS="--overlap;--mpi=pmix"
# (`srun --mpi=list` shows what Slurm offers).
cmake -S "$src" -B "$bld" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-g1" -DRADRAY_AMREX=ON \
  -DAMReX_DIR="$AMREX_DIR/lib/cmake/AMReX" -DAMReX_FFTW_IGNORE_OMP=ON \
  -DRADRAY_MPIEXEC="${RADRAY_MPIEXEC:-srun}" \
  -DRADRAY_MPIEXEC_FLAGS="${RADRAY_MPIEXEC_FLAGS:---overlap;--mpi=pmi2}" ${CMAKE_EXTRA:-}
cmake --build "$bld" -j "$ncpu"
ulimit -s unlimited
case "${CTEST_LABELS:-amrex|amrex_pm}" in
  none) ;;
  *) ctest --test-dir "$bld" -L "${CTEST_LABELS:-amrex|amrex_pm}" -LE nightly -j "${CTEST_JOBS:-4}" --output-on-failure ;;
esac
