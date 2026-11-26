#!/bin/bash
# FeF2 altermagnet paper: (1) kaynak_birlesik.txt = text sources for the stage-2 AI audit; (2) FeF2_Alter_veri.tar.gz = full data
# package for GitHub/Zenodo (inputs, outputs, logs, sums, scripts; NO wavefunctions/tmp). Login node, seconds; 0 core-h.
cd ${FEF2_DIR:-/arf/scratch/nparan/FeF2} || exit 1
shopt -s nullglob
F=(alt/fef2_alt.py alt/fef2_alt.sh alt/alt_sum.txt alt/*/alt_info.txt alt/*/alt_codes.txt alt/*/*.in alt/*/*.out
   efg/fef2_efg.py efg/fef2_efg.sh efg/efg_build.sh efg/efg_frame.py efg/efg_sum.txt efg/efg_frame.txt efg/fef2_efg_*.out
   efg/U*/*.in efg/U*/*.out efg/pseudo_gipaw/*.in efg/pseudo_gipaw/*.ld1.out
   fef2_J.dat u_relaxed_v3.txt v3_U*/orb_target.dat)
G=(); for f in "${F[@]}"; do [ -s "$f" ] && G+=("$f") || echo "### YOK: $f"; done
sha256sum "${G[@]}" > MANIFEST_FeF2_Alter.sha256
tar czf FeF2_Alter_veri.tar.gz --exclude='tmp_*' "${G[@]}" MANIFEST_FeF2_Alter.sha256
K=kaynak_birlesik.txt
{ echo "# kaynak_birlesik.txt - FeF2 altermagnet manuscript, TRUBA sources ($(date +%F)); full files in FeF2_Alter_veri.tar.gz"
  for f in alt/alt_sum.txt alt/*/alt_info.txt alt/*/alt_codes.txt efg/efg_sum.txt efg/efg_frame.txt v3_U4.51/orb_target.dat; do
    [ -s "$f" ] && { echo; echo "===== $f ====="; cat "$f"; }; done
  echo; echo "===== fef2_J.dat (set B rows: J*S^2 in meV; divide by 4 for J in the S = 2 convention) ====="; grep "B_J1-J4+J7" fef2_J.dat
  echo; echo "===== efg/U4.51/m1.in (k mesh of the 6-atom EFG cell) ====="; grep -A1 K_POINTS efg/U4.51/m1.in
  echo; echo "===== efg logs: pseudopotential preparation and production-energy check ====="; grep -h "production:\|has_gipaw\|ld1" efg/fef2_efg_*.out | sort -u
  echo; echo "===== pw.x convergence lines (alt) ====="; grep -H "convergence has been achieved" alt/*/*.out | grep -v probe | sed 's/  */ /g'
} > $K
ls -lh $K FeF2_Alter_veri.tar.gz; echo "dosya sayisi: ${#G[@]}"; md5sum $K FeF2_Alter_veri.tar.gz
