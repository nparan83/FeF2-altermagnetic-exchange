# FeF2 altermagnetic splitting vs Sears et al. (PRL 136, 226701 / arXiv:2601.04303) Fig. 3(b) - Colab, one cell.  [v3 25.11.2026: math labels (Delta J7, mu eV), Fig. A1]
# Reads from Drive: Research/DFT/FeF2/FeF2_veri_v10.tar.gz (fef2_J.dat: production J, set B) and
#                   Research/DFT/FeF2_Alter/FeF2_alt_C1.tar.gz (alt/alt_sum.txt: S_int(U), S_half, shell sums).
# Writes to Research/DFT/FeF2_Alter/: sears_fig3b_digitized.csv, figs/alt_lswt.png/.pdf, alt_lswt_table.txt.
# Physics: two-sublattice linear spin-wave theory (LSWT) of H = sum_bonds J S.S - D sum Sz^2, S = 2, J > 0 AFM, each bond once
#   (same convention as Sears et al. and fef2_J.dat / 4). Chiral splitting = |A_A(k) - A_B(k)|
#   = 4 S |sin(kx a) sin(ky a)| |d110 + 2 d111 cos(kz c)|. No dipolar term: Sears et al. state that the dipolar splitting is
#   expected to vanish at half-integer L, where Fig. 3(b) was measured (their model; not checked here).
#   Neutron set = Sears et al. Table I (J7 = (J7a + J7b)/2 = 11 ueV; text: J7a + J7b = 22 +- 7 ueV).
# Width models fitted to the digitised widths (all model-dependent; reported side by side):
#   M1  Sears et al.: width = w0 + splitting (linear offset, as in their Fig. 3(b))
#   M2  doublet: two equal Gaussians (sigma0 each) split by Delta, fitted by ONE Gaussian; "width" = Gaussian sigma
#   M2f the same with "width" = FWHM
#   M4  no splitting, kinematic broadening only: width^2 = sigma0^2 + (s dE/dH)^2 (test of an alternative explanation)
# Digitised data: Fig. 3(b) of arXiv:2601.04303v2 (600 dpi render, marker detection by disk template matching, axis calibration
#   from the tick marks; check: model dashed line read back at 0.0280 meV, model peak at 0.0672 meV vs 0.028 / 0.068).
#   Error bars are not resolvable in the figure -> unweighted fits; errors = bootstrap over points (statistical only).
import os, re, io, tarfile, numpy as np, matplotlib.pyplot as plt
from scipy.optimize import least_squares
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FEF2_ROOT', '.')
DF = os.path.join(ROOT, 'Research/DFT/FeF2'); DA = os.path.join(ROOT, 'Research/DFT/FeF2_Alter'); W = '/tmp/fef2_alt'
os.makedirs(W, exist_ok=True); os.makedirs(os.path.join(DA, 'figs'), exist_ok=True)
for f in (os.path.join(DF, 'FeF2_veri_v10.tar.gz'), os.path.join(DA, 'FeF2_alt_C1.tar.gz')):
    if not os.path.exists(f): print('missing (skipped):', f); continue   # FeF2_Alter_veri.tar.gz alone is sufficient (data repository)
    tarfile.open(f).extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
VT = os.path.join(DA, 'FeF2_Alter_veri.tar.gz')            # v3: full data package (25.11) with S_half at U = 6, 7 eV (H6, H7)
if os.path.exists(VT): tarfile.open(VT).extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
else: print('UYARI: FeF2_Alter_veri.tar.gz not in Drive -> U* from S_int scaling')
import glob
def find(n):
    f = sorted(glob.glob(os.path.join(W, '**', n), recursive=True), key=len); assert f, n + ' not found in the archives'; return f[0]
a, c, S = 4.6974, 3.3082, 2.0                                 # lattice of the DFT work (A); S = 2
NEU = {'J1': -0.030, 'J2': 0.46, 'J4': 0.005, 'J7': 0.011}     # meV, Sears et al. Table I (J7 = (J7a+J7b)/2)
D_NEU = 0.82
# ---- DFT data ----
JD = {}
for l in open(find('fef2_J.dat')):
    w = l.split()
    if len(w) > 1 and w[1] == 'B_J1-J4+J7': JD[float(w[0])] = {k: float(v) / 4 for k, v in re.findall(r'(J\d)=(-?[\d.]+)\(', l)}
SS = open(find('alt_sum.txt')).read()
SINT = {}                                                                 # U-scan table of fef2_alt.py sum: U, S_int(P1) ueV
blk = SS.split('== U scan', 1)[1].split('\n==', 1)[0]
for u, s in re.findall(r'^\s+(\d+\.\d+)\s+([+-]\d+\.\d+)\s+[+-]\d+\.\d+\s+\d+\.\d+\s', blk, re.M): SINT[float(u)] = float(s) * 1e-3
S_HALF = float(re.search(r'^\s+S_half = d110 .*?=\s+(\S+) ueV', SS, re.M).group(1)) * 1e-3
D110 = float(re.search(r'd110 \+ 2 d112 \+ \.\.\. = \(S_int \+ S_half\)/2 =\s+(\S+) ueV', SS).group(1)) * 1e-3
D111 = float(re.search(r'd111 \+ d113 \+ \.\.\. = \(S_int - S_half\)/4 =\s+(\S+) ueV', SS).group(1)) * 1e-3
assert 4.51 in SINT and 4.51 in JD, 'U_LR = 4.51 missing in alt_sum.txt U scan or fef2_J.dat'
print('S_int(U) meV:', SINT, '\nS_half %.5f  d110(+2d112..) %.5f  d111(+..) %.5f meV' % (S_HALF, D110, D111))
# ---- digitised Sears Fig. 3(b): L, H, width (meV) ----
DIG = """0.5 -0.4802 0.03739
0.5 -0.4312 0.02804
0.5 -0.4101 0.02112
0.5 -0.3929 0.04224
0.5 -0.3505 0.04622
0.5 -0.3294 0.05124
0.5 -0.3095 0.05747
0.5 -0.2897 0.04951
0.5 -0.2579 0.06838
0.5 -0.2500 0.07271
0.5 -0.2103 0.06388
0.5 -0.1693 0.05401
0.5 -0.1508 0.04657
0.5 -0.1296 0.01714
0.5 -0.1098 0.02770
0.5 -0.0899 0.03687
0.5 -0.0701 0.02562
0.5 -0.0291 0.03618
0.5 +0.0066 0.04016
0.5 +0.0304 0.03116
0.5 +0.0701 0.04172
0.5 +0.0899 0.03601
0.5 +0.1098 0.03878
0.5 +0.1336 0.04743
0.5 +0.1706 0.04951
0.5 +0.1918 0.05643
0.5 +0.2103 0.06699
0.5 +0.2407 0.06907
0.5 +0.2910 0.06059
0.5 +0.3690 0.04726
0.5 +0.3902 0.03618
0.5 +0.4101 0.03774
0.5 +0.4511 0.03480
0.5 +0.4696 0.03514
1.5 -0.4868 0.04224
1.5 -0.4696 0.02614
1.5 -0.4497 0.01852
1.5 -0.4299 0.03116
1.5 -0.4101 0.04726
1.5 -0.3889 0.03930
1.5 -0.3690 0.04103
1.5 -0.3492 0.05834
1.5 -0.3294 0.04207
1.5 -0.3082 0.07115
1.5 -0.2910 0.07028
1.5 -0.2698 0.06076
1.5 -0.2500 0.08950
1.5 -0.2302 0.07046
1.5 -0.2103 0.08136
1.5 -0.1905 0.07842
1.5 -0.1693 0.06128
1.5 -0.1508 0.06007
1.5 -0.1296 0.05661
1.5 -0.1098 0.04587
1.5 -0.0899 0.01922
1.5 -0.0701 0.04466
1.5 -0.0503 0.03289
1.5 -0.0304 0.04051
1.5 -0.0106 0.02735
1.5 +0.0106 0.01835
1.5 +0.0304 0.03653
1.5 +0.0503 0.04674
1.5 +0.0688 0.04864
1.5 +0.0899 0.04743
1.5 +0.1111 0.05089
1.5 +0.1296 0.05038
1.5 +0.1495 0.05505
1.5 +0.1693 0.05643
1.5 +0.1905 0.08656
1.5 +0.2103 0.07115
1.5 +0.2302 0.08725
1.5 +0.2500 0.07444
1.5 +0.2698 0.07288
1.5 +0.2897 0.06907
1.5 +0.3095 0.03947
1.5 +0.3294 0.06336
1.5 +0.3505 0.05263
1.5 +0.3704 0.06284
1.5 +0.3902 0.04847
1.5 +0.4101 0.02614
1.5 +0.4299 0.02666
1.5 +0.4497 0.04137
1.5 +0.4696 0.01800"""
X = np.array([[float(x) for x in l.split()] for l in DIG.strip().splitlines()]); Lg, Hg, Wg = X.T
np.savetxt(os.path.join(DA, 'sears_fig3b_digitized.csv'), X, fmt='%.5f', delimiter=',',
           header='L,H,width_meV  digitised from Sears et al. arXiv:2601.04303v2 Fig. 3(b) (red L=0.5, blue L=1.5); no error bars')
# ---- LSWT ----
SYM = {'J1': [(0, 0, 1), (0, 0, -1)], 'J3': [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)],
       'J4': [(sx, 0, sz) for sx in (1, -1) for sz in (1, -1)] + [(0, sy, sz) for sy in (1, -1) for sz in (1, -1)]}
VA, VB = [(1, 1, 0), (-1, -1, 0)], [(1, -1, 0), (-1, 1, 0)]
V8A = [(s, s, t) for s in (1, -1) for t in (1, -1)]; V8B = [(s, -s, t) for s in (1, -1) for t in (1, -1)]
def lswt(H, L, J, D, d7=0.0, d8=0.0, dconv='2S-1'):
    # modes (w_plus, w_minus) along (H,H,L); d7 = J7a - J7b (FF - perp), d8 = same for the (1,1,1) shell
    H = np.asarray(H, float); kx = ky = 2 * np.pi * H / a; kz = 2 * np.pi * L / c
    sh = lambda vs: sum(np.cos(kx * v[0] * a + ky * v[1] * a + kz * v[2] * c) for v in vs)
    js = sum(J.get(n, 0.0) * sh(v) for n, v in SYM.items()); j0 = sum(J.get(n, 0.0) * len(v) for n, v in SYM.items()) + 4 * J['J7']
    jA = js + (J['J7'] + d7 / 2) * sh(VA) + (J['J7'] - d7 / 2) * sh(VB) + d8 / 2 * (sh(V8A) - sh(V8B))
    jB = js + (J['J7'] - d7 / 2) * sh(VA) + (J['J7'] + d7 / 2) * sh(VB) - d8 / 2 * (sh(V8A) - sh(V8B))
    dt = D * (2 * S - 1) if dconv == '2S-1' else 2 * D * S
    AA = S * (8 * J['J2'] - j0 + jA) + dt; AB = S * (8 * J['J2'] - j0 + jB) + dt
    Bk = S * 8 * J['J2'] * np.cos(kx * a / 2) * np.cos(ky * a / 2) * np.cos(kz * c / 2)
    w0 = np.sqrt(((AA + AB) / 2) ** 2 - Bk ** 2); return w0 + (AA - AB) / 2, w0 - (AA - AB) / 2
for dc in ('2S-1', '2S'):
    e0, e5 = lswt(0.0, 1.5, NEU, D_NEU, dconv=dc)[0], lswt(0.5, 1.5, NEU, D_NEU, dconv=dc)[0]
    print('neutron set, anisotropy term D(%s): E(0,0,1.5) = %.3f, E(1/2,1/2,1.5) = %.3f meV' % (dc, e0, e5))
print('  (Sears Fig. 3(a): dispersion along (H,H,1.5) between ~9.9 and ~10.07 meV, read by eye -> D(2S-1) used below;'
      ' the splitting does not depend on the D convention)')
split = lambda H, L, d7, d8=0.0: np.abs(np.subtract(*lswt(H, L, NEU, D_NEU, d7, d8)))
slope = lambda H, L, h=1e-4: np.abs(np.mean(lswt(H + h, L, NEU, D_NEU), 0) - np.mean(lswt(H - h, L, NEU, D_NEU), 0)) / (2 * h)
# ---- doublet -> single-Gaussian width table ----
xs = np.linspace(-45, 45, 9001); RR = np.linspace(0, 40, 321); G = []
for r in RR:
    y = np.exp(-(xs - r / 2) ** 2 / 2) + np.exp(-(xs + r / 2) ** 2 / 2)
    G.append(abs(least_squares(lambda p: p[0] * np.exp(-xs ** 2 / (2 * p[1] ** 2)) - y, [1.5 if r < 2 else 1.0, 1 + r / 2]).x[1]))
G = np.array(G); assert np.all(np.diff(G) > 0), "doublet width table not monotonic"
gw = lambda r: np.interp(r, RR, G, right=np.nan)
K = 2 * np.sqrt(2 * np.log(2))
def model(name, p, H, L, d8=0.0):
    sp = split(H, L, p[1], d8)
    if name == 'M1': return p[0] + sp
    if name == 'M2': s0 = abs(p[0]); return s0 * gw(sp / s0)
    if name == 'M2f': s0 = abs(p[0]) / K; return K * s0 * gw(sp / s0)
    if name == 'M4': return np.sqrt(p[0] ** 2 + (p[1] * slope(H, L)) ** 2)
P0 = {'M1': [0.028, 0.005], 'M2': [0.03, 0.01], 'M2f': [0.03, 0.005], 'M4': [0.04, 0.02]}
def fit(name, idx):
    r = least_squares(lambda p: model(name, p, Hg[idx], Lg[idx]) - Wg[idx], P0[name]); return r.x, np.sqrt(np.mean(r.fun ** 2))
rng = np.random.default_rng(2026); FIT = {}
print('\nfits to the digitised widths (bootstrap 300 x over points; statistical only):')
for name in ('M1', 'M2', 'M2f', 'M4'):
    for tag, idx in (('L=0.5', Lg == 0.5), ('L=1.5', Lg == 1.5), ('both', np.ones_like(Lg, bool))):
        ii = np.where(idx)[0]; p, rms = fit(name, ii)
        bs = np.array([fit(name, rng.choice(ii, len(ii)))[0] for _ in range(300)])
        FIT[(name, tag)] = (p, bs.std(0), rms)
        lab = 'dJ7 = %6.2f +- %4.2f ueV' % (abs(p[1]) * 1e3, bs[:, 1].std() * 1e3) if name != 'M4' else 's = %.4f rlu        ' % abs(p[1])
        print('  %-3s %-5s %s   w0/sigma0 = %5.1f ueV   rms %4.1f ueV' % (name, tag, lab, abs(p[0]) * 1e3, rms * 1e3))
# ---- DFT predictions ----
J2N, J2D = NEU['J2'], JD[4.51]['J2']
UJ = sorted(JD, reverse=True)
if not min(JD[u]['J2'] for u in UJ) <= J2N <= max(JD[u]['J2'] for u in UJ): print('UYARI: J2(neutron) outside the DFT U range -> U* extrapolation clamped')
Ustar = np.interp(J2N, [JD[u]['J2'] for u in sorted(JD, reverse=True)], sorted(JD, reverse=True))
sint_star = np.interp(Ustar, sorted(SINT), [SINT[u] for u in sorted(SINT)])
PRED = {'DFT U_LR=4.51 (S_half)': (D110, D111),
        'DFT scaled to J2(neutron)': (D110 * J2N / J2D, D111 * J2N / J2D),
        'DFT at U*=%.2f (S_int x S_half/S_int)' % Ustar: (sint_star * D110 / SINT[4.51], sint_star * D111 / SINT[4.51])}
SHU = {{'H': 4.51, 'H6': 6.0, 'H7': 7.0}[v]: float(s) * 1e-3 for v, s in re.findall(r'^\s+(H\d?)\s+H1\s+dE =\s+\S+\s+S_half =\s+([+-][\d.]+) ueV', SS, re.M) if v in ('H', 'H6', 'H7')}
if len(SHU) == 3:                                             # direct S_half(U*): d110(+2d112..) = (S_int+S_half)/2, d111(+..) = (S_int-S_half)/4
    sh_star = np.interp(Ustar, sorted(SHU), [SHU[u] for u in sorted(SHU)]); del PRED[[k for k in PRED if k.startswith('DFT at U*')][0]]
    PRED['DFT at U*=%.2f (direct S_half)' % Ustar] = ((sint_star + sh_star) / 2, (sint_star - sh_star) / 4)
lines = ['# dJ7 at half-integer L (= S_half; meV x 1e3 = ueV) and the width each model predicts at H = 1/4, L = 1.5',
         '# source                                  S_half(ueV)  M1 width  M2 width(sigma)  M2f width(FWHM)']
H4 = np.array([0.25])
pk = lambda nm, d7, d8: model(nm, [FIT[(nm, 'both')][0][0], d7], H4, 1.5, d8)[0]   # width at (1/4,1/4,1.5) with the fitted w0/sigma0
for nm in ('M1', 'M2', 'M2f'):
    p = FIT[(nm, 'both')][0]; lines.append('fit %-36s %8.2f   %7.1f   %7.1f   %7.1f' % (nm + ' (both L)', abs(p[1]) * 1e3,
        pk('M1', abs(p[1]), 0) * 1e3, pk('M2', abs(p[1]), 0) * 1e3, pk('M2f', abs(p[1]), 0) * 1e3))
for k, (d7, d8) in PRED.items():
    lines.append('%-40s %8.2f   %7.1f   %7.1f   %7.1f' % (k, (d7 - 2 * d8) * 1e3, pk('M1', d7, d8) * 1e3, pk('M2', d7, d8) * 1e3, pk('M2f', d7, d8) * 1e3))
lines.append('Sears et al. illustrative value                5.00   (their Fig. 3(b) solid line: 28 + 40 = 68 ueV)')
lines.append('data near H = +-1/4 (digitised, |H|-0.25| < 0.04): mean width %.1f ueV, n = %d' % (Wg[np.abs(np.abs(Hg) - 0.25) < 0.04].mean() * 1e3, (np.abs(np.abs(Hg) - 0.25) < 0.04).sum()))
open(os.path.join(DA, 'alt_lswt_table.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n' + '\n'.join(lines))
# ---- figure ----
Hs = np.linspace(-0.5, 0.5, 401)
fig, ax = plt.subplots(1, 2, figsize=(10, 4), dpi=150)
for d7, lab, st in ((0.0, r'$\Delta J_7 = 0$', 'k:'), (abs(FIT[('M2', 'both')][0][1]), r'$\Delta J_7$ fit (M2)', 'b-'), (PRED['DFT scaled to J2(neutron)'][0], r'DFT, $J_2$-scaled', 'r--')):
    wp, wm = lswt(Hs, 1.5, NEU, D_NEU, d7, PRED['DFT scaled to J2(neutron)'][1] if st == 'r--' else 0.0)
    ax[0].plot(Hs, wp, st, lw=1.2, label=lab); ax[0].plot(Hs, wm, st, lw=1.2)
ax[0].set_xlabel('[H,H,1.5] (r.l.u.)'); ax[0].set_ylabel('E (meV)'); ax[0].set_title('(a)', fontsize=10, loc='left'); ax[0].legend(fontsize=7, loc='upper center')
for Lv, col in ((0.5, '#d62728'), (1.5, '#1f77b4')):
    m = Lg == Lv; ax[1].plot(Hg[m], Wg[m] * 1e3, 'o', ms=3.5, color=col, alpha=0.8, label='Sears, L = %.1f (digitised)' % Lv)
ax[1].plot(Hs, model('M1', [0.028, 0.005], Hs, 1.5) * 1e3, 'k-', lw=1, label=r'Sears model (M1, $\Delta J_7$ = 5 $\mu$eV)')
pM2 = FIT[('M2', 'both')][0]
ax[1].plot(Hs, model('M2', pM2, Hs, 1.5) * 1e3, 'b-', lw=1.5, label=r'M2 fit, $\Delta J_7$ = %.1f $\mu$eV' % (abs(pM2[1]) * 1e3))
for k, st in (('DFT scaled to J2(neutron)', 'r--'), ('DFT U_LR=4.51 (S_half)', 'm:')):
    LBL = {'DFT scaled to J2(neutron)': r'DFT, $J_2$-scaled', 'DFT U_LR=4.51 (S_half)': r'DFT, $U_{\rm LR}$'}
    d7, d8 = PRED[k]; ax[1].plot(Hs, model('M2', [pM2[0], d7], Hs, 1.5, d8) * 1e3, st, lw=1.5, label=LBL.get(k, k) + ' (M2)')
ax[1].set_xlabel('[H,H] (r.l.u.)'); ax[1].set_ylabel(r'Gaussian width ($\mu$eV)'); ax[1].set_ylim(0, 200); ax[1].legend(fontsize=7, ncol=2, loc='upper center')
ax[1].set_title('(b)', fontsize=10, loc='left'); fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(os.path.join(DA, 'figs', 'alt_lswt.' + e), bbox_inches='tight')
plt.show(); print('->', os.path.join(DA, 'figs'), 'alt_lswt.png/.pdf;', os.path.join(DA, 'alt_lswt_table.txt'))
