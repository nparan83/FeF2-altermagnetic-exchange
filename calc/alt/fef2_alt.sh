#!/bin/bash
#SBATCH -J fef2_alt
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=2-00:00:00
#SBATCH --output=fef2_alt_%j.out
# FeF2 altermagnetic exchange, symmetry-paired configurations (fef2_alt.py v3). v3 geometry, production settings.
# Submit from alt/, one job per variant:  sbatch -J alt_<V> --export=ALL,ALT_VARS=<V> fef2_alt.sh
#   pilot (done 12.11.2026): A (U 4.51: neel P1 tP1 P1s P2 tP2 nA nB ZA ZB), k6, e110, c12
#   stage C1: U3 U4 U5 U6 U7 (R4: neel P1 tP1 nA nB; targets v3_U<U>.0/orb_target.dat)
#             H (R8, 48 atoms, U 4.51: I1 tI1 H1 tH1 -> integer- and half-integer-L sums)
#   stage C2: O1 (R4, U 4.51, every Fe in the 1st excited minority-orbital class: neel P1 tP1 nA nB ZA ZB)
#             O2 (same, 2nd excited class: neel P1 tP1 nA nB)  -> 'orbital dependence' block of alt_sum.txt
# Resumable: finished configurations in the target orbital are skipped on resubmission.
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
cd ${SLURM_SUBMIT_DIR:-.}
R=..
for f in $R/fef2_run.sh $R/fef2_fit.py $R/u_relaxed_v3.txt $R/pseudo/Fe.pbe-spn-kjpaw_psl.0.2.1.UPF; do
  [ -s $f ] || { echo "### YOK: $f"; exit 1; }
done
python3 -c "import numpy" || { echo "### NUMPY YOK"; exit 1; }
echo "Basladi: $(date)  ALT_VARS=${ALT_VARS}"
for V in ${ALT_VARS:-A k6 e110 c12}; do
  U=$(python3 fef2_alt.py uvar $V)
  [ -s $R/v3_U$U/orb_target.dat ] || { echo "### YOK: $R/v3_U$U/orb_target.dat"; exit 1; }
  python3 fef2_alt.py run $V
done
python3 fef2_alt.py sum > /dev/null
echo "### ALT TAMAM $V $(date)"
