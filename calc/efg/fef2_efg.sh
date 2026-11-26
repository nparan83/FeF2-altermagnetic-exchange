#!/bin/bash
#SBATCH -J fef2_efg
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=0-12:00:00
#SBATCH --output=fef2_efg_%j.out
# FeF2 57Fe EFG per DFT+U orbital solution (fef2_efg.py v2). Submit from efg/ in a clean shell:
#   sbatch --export=ALL,EFG_U="4.51" fef2_efg.sh
# pw.x and gipaw.x from the self-built QE 7.2 + QE-GIPAW 7.2 (efg_build.sh, QE_SELF); ld1.x, numpy runtime from the modules.
export OMP_NUM_THREADS=1
module unuse /arf/sw/modulefiles/comp/oneapi/2023-modules > /dev/null 2>&1
module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0 > /dev/null 2>&1
cd ${SLURM_SUBMIT_DIR:-.}
S=${QE_SELF:-/arf/scratch/nparan/src}
G=$(find $S/qe-gipaw-7.2 -name gipaw.x -type f 2>/dev/null | head -1)
[ -x "$G" ] && [ -x $S/qe-7.2/bin/pw.x ] || { echo "### GIPAW/PW YOK: once efg_build.sh"; exit 1; }
command -v ld1.x > /dev/null || { echo "### LD1 YOK: apps/espresso modulu yuklenmedi"; module list 2>&1 | tail -8; exit 1; }
python3 -c "import numpy" || { echo "### NUMPY YUKLENEMEDI"; exit 1; }
export PATH=$(dirname $G):$S/qe-7.2/bin:$PATH
echo "pw.x $(which pw.x)  gipaw.x $(which gipaw.x)  ld1.x $(which ld1.x)"
for f in ../fef2_run.sh ../fef2_fit.py; do [ -s $f ] || { echo "### YOK: $f"; exit 1; }; done
echo "Basladi: $(date)  EFG_U=${EFG_U:-4.51}"
python3 fef2_efg.py prep || exit 1
for U in ${EFG_U:-4.51}; do python3 fef2_efg.py run $U; done
python3 fef2_efg.py sum > /dev/null
echo "### EFG TAMAM $(date)"
