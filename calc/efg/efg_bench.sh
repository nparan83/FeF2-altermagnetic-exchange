#!/bin/bash
#SBATCH -J efg_bench
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=0-01:00:00
#SBATCH --output=efg_bench_%j.out
# Referee checks (25.11.2026), 6-atom cell, ground state from U4.51/m1: (a) U4.51e110 = cutoffs 110/1320 Ry (EFG convergence);
# (b) U0.01 = U -> 0.01 eV (~PBE), for comparison with the all-electron PBE EFG of FeF2 (Wright et al.). ~3 core-h, ~5 min.
export OMP_NUM_THREADS=1
module unuse /arf/sw/modulefiles/comp/oneapi/2023-modules > /dev/null 2>&1
module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0 > /dev/null 2>&1
cd ${SLURM_SUBMIT_DIR:-.}
S=/arf/scratch/nparan/src; G=$(find $S/qe-gipaw-7.2 -name gipaw.x -type f | head -1)
export PATH=$(dirname $G):$S/qe-7.2/bin:$PATH
. ../fef2_run.sh
for D in U4.51e110 U0.01; do
  mkdir -p $D && cd $D || exit 1
  cp ../U4.51/m1.in m1.in; cp ../U4.51/g1.in g1.in
  [ $D = U4.51e110 ] && sed -i -E 's/(ecutwfc *= *)[0-9.d]+/\1110/; s/(ecutrho *= *)[0-9.d]+/\11320/' m1.in
  [ $D = U0.01 ] && sed -i -E 's/^( *U +Fe[0-9]*-3d +)[0-9.]+/\10.01/' m1.in
  echo "== $D"; grep -E "ecutwfc|ecutrho|^ *U +Fe" m1.in
  $MPIRUN pw.x -nk $NK -in m1.in > m1.out 2>&1
  $MPIRUN gipaw.x -nk $NK -in g1.in > g1.out 2>&1
  if grep -q "NQR/NMR SPECTROSCOPIC PARAMETERS" g1.out; then echo "### $D efg ok"; rm -rf tmp_m1; else echo "### $D EFG_FAIL (tmp kept)"; fi
  grep "^!" m1.out | tail -1; grep "convergence has been achieved" m1.out | tail -1
  cd ..
done
python3 efg_frame.py | grep -E "^U |^4\.51|^0\.01"
echo "### BENCH TAMAM $(date)"
