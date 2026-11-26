#!/bin/bash
#SBATCH -J efg_bench2
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=0-01:30:00
#SBATCH --output=efg_bench2_%j.out
# Referee checks II (26.11.2026), 6-atom ground state (U4.51/m1): (a) e110 = 110/1320 Ry with the FFT grid left to pw.x (the
# fixed nr1..nr3 of the production input are removed); (b) u +- 0.002 around u = 0.30089 (um/up) at U = 0.01 and 4.51 eV (EFG vs u).
export OMP_NUM_THREADS=1
module unuse /arf/sw/modulefiles/comp/oneapi/2023-modules > /dev/null 2>&1; module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0 > /dev/null 2>&1
cd ${SLURM_SUBMIT_DIR:-.}; S=/arf/scratch/nparan/src; G=$(find $S/qe-gipaw-7.2 -name gipaw.x -type f | head -1)
export PATH=$(dirname $G):$S/qe-7.2/bin:$PATH; . ../fef2_run.sh
grep -iE "nr[123]s? *=|ATOMIC_POSITIONS" U4.51/m1.in; grep -iE "error|%%%%" -A2 U4.51e110/m1.out 2>/dev/null | head -6
edit() { python3 - "$@" << 'PY'
import re, sys
f, ecut, du, U = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; t = open(f).read(); u0 = 0.3008929724; uu = u0 + du
if ecut != '-':
    t = re.sub(r'(ecutwfc *= *)[0-9.d]+', r'\g<1>110', t); t = re.sub(r'(ecutrho *= *)[0-9.d]+', r'\g<1>1320', t)
    t = re.sub(r'(?i)\bnr[123]s? *= *\d+ *,? *', '', t); t = re.sub(r'(?m)^[ ,]*\n', '', t)
if U != '-': t = re.sub(r'(?m)^( *U +Fe[0-9]*-3d +)[0-9.]+', r'\g<1>' + U, t)
if du != 0:
    a = t.index('ATOMIC_POSITIONS'); assert 'crystal' in t[a:a + 40], 'positions not in crystal units'; L = t[a:].splitlines(); n = 0
    for i, l in enumerate(L[1:7], 1):
        w = l.split()
        if not re.match(r'F\d*$', w[0]): continue
        for j in (1, 2):
            x = float(w[j]); m = [(c0, c1) for c0, c1 in ((u0, uu), (1 - u0, 1 - uu), (.5 + u0, .5 + uu), (.5 - u0, .5 - uu)) if abs(x - c0) < 2e-4]
            assert m, l; w[j] = '%.6f' % m[0][1]
        L[i] = '  '.join(w); n += 1
    assert n == 4, n; t = t[:a] + '\n'.join(L) + ('\n' if not L[-1] == '' else '')
open(f, 'w').write(t)
PY
}
for V in "U4.51e110 110 0 -" "U0.01um - -0.002 0.01" "U0.01up - 0.002 0.01" "U4.51um - -0.002 -" "U4.51up - 0.002 -"; do
  set -- $V; D=$1; rm -rf $D; mkdir -p $D && cd $D || exit 1; cp ../U4.51/m1.in ../U4.51/g1.in .
  edit m1.in $2 $3 $4 || { echo "### $D EDIT_FAIL"; cd ..; continue; }
  echo "== $D"; grep -E "ecutwfc|ecutrho|^ *U +Fe|^ *F" m1.in | head -8
  $MPIRUN pw.x -nk $NK -in m1.in > m1.out 2>&1; $MPIRUN gipaw.x -nk $NK -in g1.in > g1.out 2>&1
  if grep -q "NQR/NMR SPECTROSCOPIC PARAMETERS" g1.out; then echo "### $D efg ok"; rm -rf tmp_m1; else echo "### $D EFG_FAIL (tmp kept)"; grep -iE "error" -A2 m1.out g1.out | head -6; fi
  grep "^!" m1.out | tail -1; cd ..
done
python3 efg_frame.py | grep -E "^U |^4\.51|^0\.01"; echo "### BENCH2 TAMAM $(date)"
