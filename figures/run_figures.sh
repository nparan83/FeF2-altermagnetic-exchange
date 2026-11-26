#!/bin/bash
# Regenerates Fig. 1-4 and Fig. A1 outside Google Colab from this repository (Python 3, NumPy, SciPy, Matplotlib).
# The figure scripts are the Colab cells used for the article; outside Colab they read $FEF2_ROOT/Research/DFT/FeF2_Alter/,
# which this script fills with the data they need. Fig. 4 additionally needs the data set of Sears et al.,
# sears2026_fef2_magnonsplit.zip (doi:10.5281/zenodo.20029957), placed in external/ (it is not redistributed here).
set -e
REPO=$(cd "$(dirname "$0")/.." && pwd); ROOT=${ROOT:-$REPO/build}; DA=$ROOT/Research/DFT/FeF2_Alter; mkdir -p $DA
( cd $REPO/calc && tar czf $DA/FeF2_Alter_veri.tar.gz alt/alt_sum.txt fef2_J.dat efg/efg_frame.txt efg/efg_sum.txt )
export FEF2_ROOT=$ROOT MPLBACKEND=Agg
for c in alt_fig1 alt_fig2 alt_fig3 alt_lswt; do echo "== $c"; python3 $REPO/figures/${c}_colab.py > $ROOT/$c.log 2>&1; tail -1 $ROOT/$c.log; done
if [ -f $REPO/external/sears2026_fef2_magnonsplit.zip ]; then
  cp $REPO/external/sears2026_fef2_magnonsplit.zip $DA/; echo "== alt_fig4 (doublet fit, about 10 min)"
  python3 $REPO/figures/alt_fig4_colab.py > $ROOT/alt_fig4.log 2>&1; tail -1 $ROOT/alt_fig4.log
else echo "Fig. 4 skipped: put sears2026_fef2_magnonsplit.zip (doi:10.5281/zenodo.20029957) in external/"; fi
echo "figures: $DA/figs ; derived data: $DA/*.txt"
