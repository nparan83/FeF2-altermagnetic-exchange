# FeF2-altermagnetic-exchange

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24579039.svg)](https://doi.org/10.5281/zenodo.24579039)

Data and code for

> N. Paran, *Altermagnetic exchange anisotropy of FeF₂ from symmetry-paired DFT+U energies: comparison with neutron scattering and Mössbauer spectroscopy*, submitted to Physica Scripta (2026).

Archived at Zenodo: doi:[10.5281/zenodo.24579039](https://doi.org/10.5281/zenodo.24579039) (all versions; v1.0: 10.5281/zenodo.24579040).

Every number in the tables and figures of the article can be traced to a file in this repository; the map is given below. The DFT+U and EFG calculations were run with Quantum ESPRESSO 7.2 and QE-GIPAW 7.2 on the TRUBA cluster (TÜBİTAK ULAKBİM). The analysis and figure scripts need Python 3 with NumPy, SciPy and Matplotlib.

Companion data set (exchange constants `calc/fef2_J.dat`, structure, orbital control): [FeF2-TN-decomposition](https://github.com/nparan83/FeF2-TN-decomposition), doi:[10.5281/zenodo.24361610](https://doi.org/10.5281/zenodo.24361610).
Neutron data reanalysed in Sec. 3.6 and Fig. 4: J. Sears, *sears2026_fef2_magnonsplit*, doi:[10.5281/zenodo.20029957](https://doi.org/10.5281/zenodo.20029957) (not redistributed here).

## Calculations

Collinear, non-relativistic PBE+U (orthogonalized atomic projectors), PSlibrary PAW datasets Fe.pbe-spn-kjpaw_psl.0.2.1 and F.pbe-n-kjpaw_psl.0.1 (not redistributed; available from PSlibrary), cut-offs 90/1080 Ry, Marzari–Vanderbilt smearing 0.005 Ry, conv_thr 10⁻¹⁰ Ry. Experimental a = 4.6974 Å, c = 3.3082 Å; u = 0.3008929724 (`calc/u_relaxed_v3.txt`). U = 4.51 eV (linear response) unless stated.

Exchange convention: H = Σ⟨ij⟩ J_ij **S**_i·**S**_j − D Σ (S_i^z)², S = 2, each bond counted once, J > 0 antiferromagnetic. Shell sums S_int = Δ(110) + 2Δ(111) + …, S_half = Δ(110) − 2Δ(111) + …, with Δ(1,1,n) = J^FF − J^⊥ (linear Fe–F···F–Fe path minus crossed path; J_7a − J_7b for n = 0).

Symmetry pairs: for every configuration C the partner τC (code label `tC`, e.g. `tP1` = τP1 in the article) is the same spin pattern translated by τ = (½,½,½) onto the other sublattice; E(C) − E(τC) = −32 S_int (P1, R4 cell), −16 S_int (nA/nB), −64 S_int (I1, R8 cell), −64 S_half (H1, R8 cell), in meV per cell.

## Layout

| Folder | Content |
|---|---|
| `calc/alt/<variant>/` | symmetry-paired SCF runs (`*.in`, `*.out.gz`; `*_probe.*` = one-iteration orbital probe), `alt_info.txt` (settings), `alt_codes.txt` (per-Fe orbital codes and overlaps) |
| `calc/alt/alt_sum.txt` | summary of all pair differences and shell sums, produced by `python3 fef2_alt.py sum` |
| `calc/alt/fef2_alt.py`, `fef2_alt.sh` | configuration generator, orbital control, run driver (SLURM) and summary |
| `calc/efg/U<U>/` | ⁵⁷Fe EFG, 6-atom AFM cell: `m1…m5.in/out` = pw.x for the five orbital classes, `g1…g5.in/out` = gipaw.x |
| `calc/efg/U0.01`, `U4.51e110`, `U0.01um/up`, `U4.51um/up` | EFG benchmarks: U → 0, cut-off 110/1320 Ry, u ∓ 0.002 (`U4.51up` converged to the d(x²−y²) class and is not used) |
| `calc/efg/efg_sum.txt`, `efg_frame.txt` | EFG tables (principal components, axes, V_cc), produced by `fef2_efg.py sum` and `efg_frame.py` |
| `calc/efg/pseudo_gipaw/` | ld1.x inputs used to regenerate the Fe dataset with GIPAW reconstruction data (ld1.x 7.2) |
| `calc/efg/*.sh`, `*.py` | build script (QE 7.2 + QE-GIPAW 7.2), EFG driver, benchmark jobs, frame analysis |
| `calc/v3_U<U>/orb_target.dat` | reference minority orbitals and orbital classes (from the companion data set) |
| `calc/fef2_J.dat`, `calc/fef2_fit.py` | exchange constants J(U) used for normalization and the parser needed by `fef2_alt.py` (companion data set) |
| `calc/MANIFEST_FeF2_Alter.sha256` | SHA-256 of every file of the original package (outputs uncompressed) |
| `data/` | derived data files (see the map below) |
| `scripts/` | stand-alone analysis scripts |
| `figures/` | figure scripts (the Google Colab cells used for the article) and `run_figures.sh` |

Output files are gzip-compressed; `gunzip -r calc` restores the original package.

**Variants in `calc/alt/`.** `A`: R4 cell, U = 4.51 eV, all configurations (neel, P1/tP1, P2/tP2, nA/nB, P1s, ZA/ZB). `k6`, `e110`, `c12`: P1/tP1 with a 6×3×10 mesh, 110/1320 Ry, and conv_thr 10⁻¹² Ry with mixing 0.2. `U3`…`U7`: U scan (neel, P1/tP1, nA/nB). `H`: R8 cell at 4.51 eV (I1/tI1, H1/tH1); `H6`, `H7`: H1/tH1 at U = 6 and 7 eV. `O1`, `O2`: every Fe in the d(x²−y²) and (d_xz + d_yz)/√2 orbital class.

## From files to results

| Manuscript item | Data file | Produced by |
|---|---|---|
| Table I, Sec. 3.1 (pair differences, null tests, numerical noise) | `calc/alt/alt_sum.txt` (variants A, k6, e110, c12) | `calc/alt/fef2_alt.py sum` |
| Eq. (4), Sec. 2.3 (bond counting to 14.5 Å, signed bond-count matrix) | `data/design_check*.txt`, `data/bond_counts_fef2_alt.txt` | `scripts/design_check*.py`, `calc/alt/fef2_alt.py bonds` |
| Table II, Sec. 3.2, Fig. 2 (U dependence, S/J₂, (J_7a+J_7b)/J₂, U*) | `calc/alt/alt_sum.txt` (U3…U7), `calc/fef2_J.dat`, `data/alt_fig24_data.txt` | `figures/alt_fig2_colab.py` |
| Sec. 3.3, Fig. 2 (S_half at U = 4.51, 6, 7 eV; odd shells; S_half(U*)) | `calc/alt/alt_sum.txt` (H, H6, H7), `data/alt_fig24_data.txt` | `calc/alt/fef2_alt.py sum`, `figures/alt_fig2_colab.py` |
| Sec. 3.4, Table III (orbital classes O1, O2) | `calc/alt/alt_sum.txt` (O1, O2) | `calc/alt/fef2_alt.py sum` |
| Sec. 3.5, Table III, Fig. 3 (EFG of the five classes, U scan) | `calc/efg/efg_frame.txt`, `calc/efg/efg_sum.txt`, `data/alt_fig24_data.txt` | `calc/efg/efg_frame.py`, `figures/alt_fig3_colab.py` |
| Sec. 3.5 (EFG benchmarks: U → 0, cut-off, u sensitivity) | `data/efg_frame_with_benchmarks.txt` | `calc/efg/efg_bench.sh`, `efg_bench2.sh`, `efg_frame.py` |
| Sec. 2.7, Appendix B (Mössbauer refit, sign check) | `data/wertheim_refit.txt` | `scripts/wertheim_refit.py` |
| Sec. 3.6, Fig. 4 (doublet fit of the published map) | `data/sears_doublet_fit.txt` | `figures/alt_fig4_colab.py` (needs the Sears data set) |
| Sec. 3.6 (fit variants, single broadened peak) | `data/ins_variants.txt` | `scripts/ins_variants.py <path to fig3_maps.pkl>` |
| Sec. 2.5, Appendix A, Table A1, Fig. A1 (LSWT, width models) | `data/alt_lswt_table.txt`, `data/sears_fig3b_digitized.csv` | `figures/alt_lswt_colab.py` |
| Fig. 1 (geometry, P1/τP1) | — | `figures/alt_fig1_colab.py` |
| Computational cost | wall times in the `.out` files and `alt_sum.txt` | — |

`data/sears_fig3b_digitized.csv` is our digitization of Fig. 3(b) of Sears *et al.*, Phys. Rev. Lett. 136, 226701 (2026), used only in Appendix A.

## Reproducing

```bash
gunzip -r calc                                   # restore the outputs
(cd calc/alt && python3 fef2_alt.py sum)         # = calc/alt/alt_sum.txt
(cd calc/efg && python3 efg_frame.py)            # = data/efg_frame_with_benchmarks.txt
python3 scripts/wertheim_refit.py                # = data/wertheim_refit.txt
bash figures/run_figures.sh                      # Fig. 1-3, A1 (+ Fig. 4 if external/sears2026_fef2_magnonsplit.zip is present)
```

The figure scripts were written as Google Colab cells that read the data package from Google Drive; outside Colab they read `$FEF2_ROOT/Research/DFT/FeF2_Alter/`, which `run_figures.sh` prepares from this repository. The files produced this way are identical to those in `data/`.

The scripts were written with the assistance of a generative AI tool (Claude, Anthropic); all calculations and numbers were checked by the author.

## License

Code: MIT (see `LICENSE`). Data: CC BY 4.0 (Zenodo record).
