# Referee-requested robustness tests of the doublet fit (25.11.2026). Same data and line shape as sears_doublet_colab.py.
import sys, pickle, numpy as np
from scipy.optimize import least_squares
d = pickle.load(open(sys.argv[1] if len(sys.argv) > 1 else 'fig3_maps.pkl', 'rb'))
h, e, M = d['hhvalues'], d['energy'], d['map1']; hc, ec = (h[:-1] + h[1:]) / 2, (e[:-1] + e[1:]) / 2
def mix(x, A, e0, sg, sl): return np.where(x >= e0, A * np.exp(-(x - e0) ** 2 / (2 * sg * sg)), A * sl ** 2 / ((x - e0) ** 2 + sl ** 2))
S2 = lambda H: np.sin(2 * np.pi * H) ** 2
def columns(sel, lo=0.45, hi=0.35):
    out = []
    for j in np.where(sel(hc))[0]:
        y = M[:, j]; ok = ~np.isnan(y); e0 = ec[ok][np.argmax(y[ok])]; w = ok & (ec > e0 - lo) & (ec < e0 + hi); out.append((hc[j], ec[w], y[w], e0))
    return out
def fit(cols, model='doublet', weight=None):
    ng = {'doublet': 3, 'wfree': 4, 'single': 3}[model]
    def res(p):
        g = p[:ng]; r = []
        for k, (H, x, y, e0) in enumerate(cols):
            A, c, b = p[ng + 3 * k:ng + 3 * k + 3]
            if model == 'single':      # one peak whose Gaussian width grows as the splitting would: sigma^2 = sg^2 + (s sin^2)^2
                f = 2 * mix(x, A, c, np.hypot(g[1], g[0] * S2(H)), g[2]) + b
            else:
                dl = 8 * S2(H) * abs(g[0]); wt = g[3] if model == 'wfree' else 0.5
                f = 2 * (wt * mix(x, A, c + dl / 2, g[1], g[2]) + (1 - wt) * mix(x, A, c - dl / 2, g[1], g[2])) + b
            rr = f - y
            if weight == 'poisson': rr = rr / np.sqrt(np.maximum(y, 0.01))
            r.append(rr)
        return np.concatenate(r)
    g0 = {'doublet': [0.011, 0.032, 0.098], 'wfree': [0.011, 0.032, 0.098, 0.5], 'single': [0.05, 0.032, 0.098]}[model]
    lo = {'doublet': [0, 0.005, 0.01], 'wfree': [0, 0.005, 0.01, 0.05], 'single': [0, 0.005, 0.01]}[model]
    hi = {'doublet': [0.05, 0.2, 0.5], 'wfree': [0.05, 0.2, 0.5, 0.95], 'single': [0.5, 0.2, 0.5]}[model]
    pl = []; [pl.extend([y.max() / 2, e0, max(np.median(y[:3]), 0)]) for H, x, y, e0 in cols]
    r = least_squares(res, np.r_[g0, pl], bounds=(np.r_[lo, [-np.inf] * 3 * len(cols)], np.r_[hi, [np.inf] * 3 * len(cols)]))
    return r
allc = columns(lambda H: np.abs(H) < 0.5)
base = fit(allc); rss0 = 2 * base.cost
print('base doublet |H|<0.5: dJ7 = %.2f ueV  sg %.1f  sl %.1f  RSS %.5f  N %d' % (base.x[0] * 1e3, base.x[1] * 1e3, base.x[2] * 1e3, rss0, len(base.fun)))
for lab, cols, kw in (('H > 0 only', columns(lambda H: (H > 0) & (H < 0.5)), {}), ('H < 0 only', columns(lambda H: (H < 0) & (H > -0.5)), {}),
                      ('Poisson-like weights', allc, {'weight': 'poisson'}), ('free branch weight', allc, {'model': 'wfree'})):
    r = fit(cols, **kw); x = r.x
    print('%-22s dJ7 = %.2f ueV  sg %.1f  sl %.1f%s' % (lab, abs(x[0]) * 1e3, x[1] * 1e3, x[2] * 1e3, ('  w = %.3f' % x[3]) if kw.get('model') == 'wfree' else ''))
r = fit(allc, model='single')
print('single peak, sigma_g^2 = sg^2 + (s sin^2 2piH)^2: s = %.1f ueV  sg %.1f  sl %.1f  RSS %.5f  (doublet RSS %.5f, ratio %.3f)' % (r.x[0] * 1e3, r.x[1] * 1e3, r.x[2] * 1e3, 2 * r.cost, rss0, 2 * r.cost / rss0))
# noise model from the published cuts (err vs intensity)
for k in (1, 2):
    c, er = d['cut%d' % k], d['err%d' % k]; ok = np.isfinite(c) & np.isfinite(er) & (c > 0)
    print('cut%d: corr(err^2, I) = %.2f; err/sqrt(I) median %.3f, err median %.4f' % (k, np.corrcoef(er[ok] ** 2, c[ok])[0, 1], np.median(er[ok] / np.sqrt(c[ok])), np.median(er[ok])))
