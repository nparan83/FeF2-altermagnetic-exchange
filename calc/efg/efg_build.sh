#!/bin/bash
#SBATCH -J qe_build
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=0-03:00:00
#SBATCH --output=qe_build_%j.out
# v3: QE 7.2 (pw) + QE-GIPAW 7.2. Only the 64-bit oneAPI 2023 components (the comp/oneapi/2023 bundle also loads
# compiler32/icc32/mkl32 and v2.x built 32-bit objects); clean tree from git; BLAS/LAPACK = MKL; C = gcc.
export OMP_NUM_THREADS=1
module purge; module use /arf/sw/modulefiles/comp/oneapi/2023-modules; module load compiler/2023.0.0 mkl/2023.0.0 mpi/2021.8.0
ifort -V 2>&1 | grep -q "Intel(R) 64, Version" || { echo "### ifort 64 bit degil:"; ifort -V 2>&1 | head -2; exit 1; }
S=${QE_SELF:-/arf/scratch/nparan/src}; MKL="-L${MKLROOT}/lib/intel64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core"
echo "Basladi: $(date)  $(ifort -V 2>&1 | head -1)  MKLROOT=$MKLROOT  gcc=$(gcc -dumpversion)"
cd $S/qe-7.2 || exit 1; git clean -xdfq; git submodule foreach -q git clean -xdfq
./configure MPIF90=mpiifort F90=ifort CC=gcc CFLAGS=-O2 --with-scalapack=no --enable-openmp=no BLAS_LIBS="$MKL" LAPACK_LIBS="$MKL" > configure_efg.log 2>&1 \
  || { echo "### QE CONFIGURE"; tail -30 configure_efg.log; exit 1; }
grep -E "^(MPIF90|DFLAGS|BLAS_LIBS|LAPACK_LIBS|FFT_LIBS)" make.inc
grep -qE "^(BLAS|LAPACK)_LIBS.*external/lapack" make.inc && { echo "### LAPACK hala ic kutuphane"; exit 1; }
make -j 16 pw > make_pw_efg.log 2>&1 || { echo "### MAKE PW"; grep -n -i -m 20 -E "error |cannot find|undefined reference|catastrophic" make_pw_efg.log; tail -20 make_pw_efg.log; exit 1; }
cd $S/qe-gipaw-7.2 || exit 1; git clean -xdfq
./configure --with-qe-source=$S/qe-7.2 > configure_efg.log 2>&1 || { echo "### GIPAW CONFIGURE"; tail -30 configure_efg.log; exit 1; }
make -j 8 > make_efg.log 2>&1 || { echo "### MAKE GIPAW"; grep -n -i -m 20 -E "error |cannot find|undefined reference" make_efg.log; tail -20 make_efg.log; exit 1; }
G=$(find $S/qe-gipaw-7.2 -name gipaw.x -type f | head -1); [ -x "$G" ] || { echo "### gipaw.x olusmadi"; exit 1; }
file $S/qe-7.2/bin/pw.x $G | sed 's/, with debug_info.*//'
echo "### BUILD TAMAM $(date)  pw.x=$S/qe-7.2/bin/pw.x  gipaw.x=$G"
