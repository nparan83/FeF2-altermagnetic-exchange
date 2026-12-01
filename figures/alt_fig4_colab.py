# FeF2: doublet fit of the Sears et al. INS map along (H,H,1.5) -> |J7a - J7b| (Fig. 4; was Fig. 3). v3 (25.11.2026, referee revision): profile axis = Delta RSS / sigma^2
#   (residual-scaled, model-internal), grey band = polarized INS 10 +- 3 ueV (Smith et al. arXiv:2611.18182), output alt_fig4_ins. v2: print size, cache.
#   larger fonts, and a cache: the fit (~10 min) runs once and is saved to Drive FeF2_Alter/sears_doublet_fit_cache.npz; later runs only redraw (seconds).
#   Set REFIT = True to redo the fit. Results file sears_doublet_fit.txt is written only when the fit runs.
# Data: Zenodo record of Sears, Garlea, Lederman, Tranquada, Zaliznyak, PRL 136, 226701 (2026) (Data Availability: code 20029957),
#   Drive Research/DFT/FeF2_Alter/sears2026_fef2_magnonsplit.zip -> repo/fig3_maps.pkl (map1: intensity vs E, H at L = 1.5;
#   the data of their Fig. 3(a)), repo/datapoints/l_1p5_mix_nosymm.txt (their Fig. 3(b) widths), repo/hh1p5_disp_noam.csv (their model).
# Their line shape (fig3.py, function mix): Gaussian (sigma_g) above the peak, Lorentzian (HWHM sigma_l) below; their Fig. 3(b)
#   "width" = sigma_g of a single such peak. Here every H column is fitted with TWO such peaks (equal weight, common sigma_g, sigma_l)
#   split by the LSWT chiral splitting 4S|sin(kx a) sin(ky a)| |dJ7| = 8 sin^2(2 pi H) |dJ7| (S = 2; dJ7 = S_half at L = 1.5;
#   dipolar splitting taken as zero at half-integer L, as stated by Sears et al.). Global: dJ7, sigma_g, sigma_l; per column: A, E0, bkg.
# Runtime ~10 min on Colab (one global fit = 153 parameters). No pixel errors in the file -> unweighted; errors from the residual-scaled curvature, a chi2 profile and a bootstrap over H columns.
# DFT values from Drive Research/DFT/FeF2_Alter/FeF2_alt_C1.tar.gz (alt/alt_sum.txt) and FeF2/FeF2_veri_v10.tar.gz (fef2_J.dat).
import os, re, io, glob, zipfile, tarfile, pickle, numpy as np, matplotlib.pyplot as plt
from scipy.optimize import least_squares
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FEF2_ROOT', '.')
DA = os.path.join(ROOT, 'Research/DFT/FeF2_Alter'); CACHE = os.path.join(DA, 'sears_doublet_fit_cache.npz'); REFIT = False
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 7.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8})
def mix(x, A, e0, sg, sl): return np.where(x >= e0, A * np.exp(-(x - e0) ** 2 / (2 * sg * sg)), A * sl ** 2 / ((x - e0) ** 2 + sl ** 2))
split = lambda H, dJ: 8 * np.sin(2 * np.pi * H) ** 2 * abs(dJ)
FRESH = REFIT or not os.path.exists(CACHE)
if FRESH:
    DF = os.path.join(ROOT, 'Research/DFT/FeF2'); W = '/tmp/sears'; os.makedirs(W, exist_ok=True)
    zipfile.ZipFile(os.path.join(DA, 'sears2026_fef2_magnonsplit.zip')).extractall(W)
    for f in (os.path.join(DA, 'FeF2_alt_C1.tar.gz'), os.path.join(DF, 'FeF2_veri_v10.tar.gz'), os.path.join(DA, 'FeF2_Alter_veri.tar.gz')):
        if not os.path.exists(f): print('missing (skipped):', f); continue
        tarfile.open(f).extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
    find = lambda n: sorted(glob.glob(os.path.join(W, '**', n), recursive=True), key=len)[0]
    class NumpyOnly(pickle.Unpickler):                      # the pickle holds numpy arrays only (checked: numpy _reconstruct)
        def find_class(self, mod, name):
            if mod.split('.')[0] != 'numpy': raise pickle.UnpicklingError('blocked: %s.%s' % (mod, name))
            return super().find_class(mod, name)
    d = NumpyOnly(open(find('fig3_maps.pkl'), 'rb')).load()
    h, e, M = d['hhvalues'], d['energy'], d['map1']; hc, ec = (h[:-1] + h[1:]) / 2, (e[:-1] + e[1:]) / 2
    def columns(lo=0.45, hi=0.35, hmax=0.5):
        out = []
        for j in np.where((hc > -hmax) & (hc < hmax))[0]:
            y = M[:, j]; ok = ~np.isnan(y); e0 = ec[ok][np.argmax(y[ok])]; w = ok & (ec > e0 - lo) & (ec < e0 + hi); out.append((hc[j], ec[w], y[w], e0))
        return out
    disp = np.genfromtxt(find('hh1p5_disp_noam.csv'))[0]; harr = np.linspace(-0.49, 0.51, 51)   # Sears model, no altermagnetism
    slope = lambda H: np.abs(np.gradient(disp, harr))[np.clip(np.searchsorted(harr, H), 0, 50)]          # |dE/dH| for the kinematic variant
    def fit(cols, fix=None, p0=None, kin=False):
        ng = 4 if kin else 3
        def res(p):
            g = p[:ng].copy(); g[0] = g[0] if fix is None else fix; r = []
            for k, (H, x, y, e0) in enumerate(cols):
                A, c, b = p[ng + 3 * k:ng + 3 * k + 3]; dl = split(H, g[0]); sg = np.hypot(g[1], g[3] * slope(H)) if kin else g[1]
                r.append(mix(x, A, c + dl / 2, sg, g[2]) + mix(x, A, c - dl / 2, sg, g[2]) + b - y)
            return np.concatenate(r)
        pl = []; [pl.extend([y.max() / 2, e0, max(np.median(y[:3]), 0)]) for H, x, y, e0 in cols]
        g0, lo, hi = [0.01, 0.03, 0.09] + [0.01] * kin, [0, 0.005, 0.01] + [0] * kin, [0.05, 0.2, 0.5] + [0.5] * kin
        x0 = np.r_[g0, pl] if p0 is None else p0.copy()
        if fix is not None: x0[0] = fix
        return least_squares(res, x0, bounds=(np.r_[lo, [-np.inf] * 3 * len(cols)], np.r_[hi, [np.inf] * 3 * len(cols)]))
    cols = columns(); r = fit(cols); N, P = len(r.fun), len(r.x); s2 = 2 * r.cost / (N - P)
    cov = np.linalg.pinv(r.jac.T @ r.jac) * s2; dJ, edJ = r.x[0], np.sqrt(cov[0, 0])
    grid = np.r_[0.004, 0.007, 0.009, 0.010, 0.011, 0.012, 0.013, 0.015, 0.018, 0.022, 0.026]
    dchi = np.array([2 * (fit(cols, g, r.x).cost - r.cost) / s2 for g in grid])
    rng = np.random.default_rng(7)
    def boot():
        idx = rng.choice(len(cols), len(cols)); return fit([cols[k] for k in idx], p0=np.r_[r.x[:3], np.concatenate([r.x[3 + 3 * k:6 + 3 * k] for k in idx])]).x[0]
    bs = np.array([boot() for _ in range(20)])
    var = {lab: fit(columns(*a)).x[0] for lab, a in (('narrow E window', (0.30, 0.25)), ('wide E window', (0.6, 0.5)), ('|H| < 0.4', (0.45, 0.35, 0.4)))}
    var['kinematic sigma(H)'] = fit(cols, kin=True).x[0]
    SS = open(find('alt_sum.txt')).read()
    S_HALF = float(re.search(r'^\s+S_half = d110 .*?=\s+(\S+) ueV', SS, re.M).group(1)) * 1e-3
    SINT = {float(u): float(s) * 1e-3 for u, s in re.findall(r'^\s+(\d+\.\d+)\s+([+-]\d+\.\d+)\s+[+-]\d+\.\d+\s+\d+\.\d+\s', SS.split('== U scan', 1)[1].split('\n==', 1)[0], re.M)}
    JD = {float(l.split()[0]): float(re.search(r'J2=(-?[\d.]+)\(', l).group(1)) / 4 for l in open(find('fef2_J.dat')) if len(l.split()) > 1 and l.split()[1] == 'B_J1-J4+J7'}
    UJ = sorted(JD, reverse=True); Ustar = np.interp(0.46, [JD[u] for u in UJ], UJ)
    PRED = {'DFT U_LR = 4.51': S_HALF, 'DFT, J2 scaled to neutron': S_HALF * 0.46 / JD[4.51],
            'DFT U* = %.2f' % Ustar: np.interp(Ustar, sorted(SINT), [SINT[u] for u in sorted(SINT)]) * S_HALF / SINT[4.51], 'Sears illustrative': 0.005}
    SHD = {{'H': 4.51, 'H6': 6.0, 'H7': 7.0}[v]: float(s) * 1e-3 for v, s in re.findall(r'^\s+(H\d?)\s+H1\s+dE =\s+\S+\s+S_half =\s+([+-][\d.]+) ueV', SS, re.M) if v in ('H', 'H6', 'H7')}
    if len(SHD) == 3: PRED['DFT U* = %.2f' % Ustar] = np.interp(Ustar, sorted(SHD), [SHD[u] for u in sorted(SHD)])   # v3: direct S_half(U*)
    lines = ['# direct doublet fit of the Sears (H,H,1.5) map (fig3_maps.pkl), |H| < 0.5, %d columns, %d points' % (len(cols), N),
             'dJ7 = %.2f +- %.2f ueV (curvature)  bootstrap %.2f +- %.2f ueV  sigma_g %.1f ueV  sigma_l %.1f ueV' % (dJ * 1e3, edJ * 1e3, bs.mean() * 1e3, bs.std() * 1e3, r.x[1] * 1e3, r.x[2] * 1e3)]
    lines += ['variant %-16s dJ7 = %.2f ueV' % (k, v * 1e3) for k, v in var.items()]
    lines += ['%-28s dJ7 = %6.2f ueV  ratio to fit %.2f  dchi2 = %.0f' % (k, v * 1e3, v / dJ, 2 * (fit(cols, v, r.x).cost - r.cost) / s2) for k, v in PRED.items()]
    open(os.path.join(DA, 'sears_doublet_fit.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
    Hs = np.array([c[0] for c in cols]); E0 = np.array([r.x[3 + 3 * k + 1] for k in range(len(cols))]); CUT = []
    for Hq in (0.01, 0.25):
        k = int(np.argmin(np.abs(Hs - Hq))); H, x, y, e0 = cols[k]; CUT.append(np.r_[H, r.x[3 + 3 * k:6 + 3 * k], x, y])
    np.savez(CACHE, h=h, e=e, M=M, Hs=Hs, E0=E0, gl=r.x[:3], grid=grid, dchi=dchi, pk=np.array(list(PRED.keys())), pv=np.array(list(PRED.values())),
             cut0=CUT[0], cut1=CUT[1])
C = np.load(CACHE); h, e, M, Hs, E0, (dJ, sg, sl), grid, dchi = C['h'], C['e'], C['M'], C['Hs'], C['E0'], C['gl'], C['grid'], C['dchi']
LAB = {'DFT U_LR': r'DFT, $U_{\rm LR}$', 'DFT, J2': r'DFT, $J_2$-scaled', 'DFT U*': r'DFT, $U^*$', 'Sears': 'Sears et al. (illustr.)'}
PRED = {next(v for k2, v in LAB.items() if k.startswith(k2)): float(x) for k, x in zip(C['pk'], C['pv'])}
VT = os.path.join(DA, 'FeF2_Alter_veri.tar.gz')       # v3: U* line from the direct S_half(U) at U = 4.51, 6, 7 eV (H, H6, H7), not by scaling
if os.path.exists(VT):
    with tarfile.open(VT) as T: SS2 = T.extractfile('alt/alt_sum.txt').read().decode(); JS = T.extractfile('fef2_J.dat').read().decode()
    SH = {{'H': 4.51, 'H6': 6.0, 'H7': 7.0}[v]: float(s) for v, s in re.findall(r'^\s+(H\d?)\s+H1\s+dE =\s+\S+\s+S_half =\s+([+-][\d.]+) ueV', SS2, re.M) if v in ('H', 'H6', 'H7')}
    JD2 = {float(l.split()[0]): float(re.search(r'J2=(-?[\d.]+)\(', l).group(1)) / 4 for l in JS.splitlines() if len(l.split()) > 1 and l.split()[1] == 'B_J1-J4+J7'}
    UJ2 = sorted(JD2, reverse=True); Us2 = np.interp(0.46, [JD2[u] for u in UJ2], UJ2)
    if len(SH) == 3:
        PRED[r'DFT, $U^*$'] = np.interp(Us2, sorted(SH), [SH[u] for u in sorted(SH)]) * 1e-3
        print('U* = %.2f eV: direct S_half = %.2f ueV, ratio to fit %.2f, to polarized INS (10 ueV) %.2f' % (Us2, PRED[r'DFT, $U^*$'] * 1e3, PRED[r'DFT, $U^*$'] / dJ, PRED[r'DFT, $U^*$'] * 1e2))
        TXT = os.path.join(DA, 'sears_doublet_fit.txt')
        if os.path.exists(TXT) and not FRESH:           # replace the scaled U* line of the fit summary by the direct value (dchi2 needs REFIT = True)
            L = [l for l in open(TXT).read().splitlines() if not l.startswith('DFT U* = ')]
            L.insert(next(i for i, l in enumerate(L) if l.startswith('DFT, J2 scaled')) + 1, 'DFT U* = %.2f (direct S_half) dJ7 = %6.2f ueV  ratio to fit %.2f' % (Us2, PRED[r'DFT, $U^*$'] * 1e3, PRED[r'DFT, $U^*$'] / dJ))
            open(TXT, 'w').write('\n'.join(L) + '\n')
    else: print('UYARI: H6/H7 rows not found in', VT)
else: print('UYARI: FeF2_Alter_veri.tar.gz not in Drive -> U* line from the old S_int scaling')
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), dpi=200, gridspec_kw={'width_ratios': [1.15, 1, 1]})
pc = ax[0].pcolormesh(h, e, M, vmin=0, vmax=0.12, cmap='Spectral_r', shading='flat', rasterized=True)
cb = fig.colorbar(pc, ax=ax[0], pad=0.02, fraction=0.06); cb.set_label('Intensity (arb. units)', fontsize=7); cb.ax.tick_params(labelsize=6.5); ax[0].set_xlim(-0.5, 0.5); ax[0].set_ylim(9.6, 10.25)
ax[0].plot(Hs, E0 + split(Hs, dJ) / 2, 'w-', lw=0.9); ax[0].plot(Hs, E0 - split(Hs, dJ) / 2, 'w-', lw=0.9)
ax[0].set_xlabel('$[H,H,1.5]$ (r.l.u.)'); ax[0].set_ylabel('$E$ (meV)'); ax[0].set_title('(a)', loc='left')
ax[1].plot(grid * 1e3, dchi, 'k.-', ms=3, lw=0.9)
SHORT = [(r'$U_{\rm LR}$', 'right'), (r'$J_2$-scaled', 'left'), (r'$U^*$', 'right'), ('Sears et al.', 'left')]
for (k, v), c, (t, side) in zip(PRED.items(), ('C3', 'C1', 'C2', 'C7'), SHORT):
    ax[1].axvline(v * 1e3, color=c, ls='--', lw=1); ax[1].text(v * 1e3 + (0.9 if side == 'left' else -0.9), 2.5e4, t, rotation=90, ha='center', va='top', fontsize=7.5, color=c)
ax[1].axvspan(7, 13, color='0.75', alpha=0.5, lw=0); ax[1].text(10, 3, 'polarized\nINS', ha='center', fontsize=7)
ax[1].set_yscale('symlog', linthresh=10); ax[1].set_ylim(0, 4e4); ax[1].set_xlim(3, 28); ax[1].set_xlabel(r'$J_{7a}-J_{7b}$ ($\mu$eV)'); ax[1].set_ylabel(r'$\Delta\mathrm{RSS}/\hat\sigma^2$')
ax[1].set_title('(b)', loc='left')
for cut, off in ((C['cut0'], 0.06), (C['cut1'], 0.0)):
    H, A, c0, b = cut[:4]; n = (len(cut) - 4) // 2; x, y = cut[4:4 + n], cut[4 + n:]; xx = np.linspace(x.min(), x.max(), 300); dl = split(H, dJ)
    ax[2].plot(x, y + off, 'ko', ms=2.2); ax[2].plot(xx, mix(xx, A, c0 + dl / 2, sg, sl) + mix(xx, A, c0 - dl / 2, sg, sl) + b + off, 'C0-', lw=1)
    ax[2].text(x.max(), off + 0.035, '$H$ = %.2f' % H, fontsize=8, ha='right')
ax[2].set_xlabel('$E$ (meV)'); ax[2].set_ylabel('intensity (arb. units)'); ax[2].set_title('(c)', loc='left')
fig.tight_layout(w_pad=0.8); os.makedirs(os.path.join(DA, 'figs'), exist_ok=True)
for x in ('png', 'pdf'): fig.savefig(os.path.join(DA, 'figs', 'alt_fig4_ins.' + x), bbox_inches='tight')
plt.show(); print('->', os.path.join(DA, 'figs', 'alt_fig4_ins.png/.pdf'), '| cache', CACHE)
