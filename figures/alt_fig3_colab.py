# FeF2 altermagnet paper, Fig. 3 (was Fig. 4): 57Fe EFG of the orbital classes vs Mossbauer. v3 (25.11.2026, referee revision): 4.2 K reference
#   eQV_cc/4 = -(1-eta)/2 * eQV_zz/4 with Q.S. 0.285 cm/s, eta 0.40 -> -0.04165 cm/s (was -0.0415); SI notation eQV/4; output alt_fig3_efg.
# Inputs (Drive): Research/DFT/FeF2_Alter/FeF2_efg_sonuc_Uscan.tar.gz (efg/efg_frame.txt), FeF2_alt_C2.tar.gz and FeF2/FeF2_veri_v10.tar.gz (U* from J2(U)).
# Experiment: eQV_cc/4 = -0.0429 cm/s (45 K; refit of Wertheim 1961 Table I) and -0.04165 cm/s (4.2 K; Wertheim & Buchanan 1967: Q.S. 0.285 cm/s,
#   eta 0.40, smallest component along c). eQV/4 = 0.080849 cm/s per Ha/bohr^2 (Q = 0.16 b). Output: figs/alt_fig3_efg.png/.pdf.
import os, re, glob, tarfile, numpy as np, matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8})
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FEF2_ROOT', '.')
DA = os.path.join(ROOT, 'Research/DFT/FeF2_Alter'); DF = os.path.join(ROOT, 'Research/DFT/FeF2'); W = '/tmp/fig24'; os.makedirs(W, exist_ok=True)
for f in (os.path.join(DA, 'FeF2_alt_C2.tar.gz'), os.path.join(DF, 'FeF2_veri_v10.tar.gz'), os.path.join(DA, 'FeF2_efg_sonuc_Uscan.tar.gz'), os.path.join(DA, 'FeF2_Alter_veri.tar.gz')):
    if not os.path.exists(f): print('missing (skipped):', f); continue   # FeF2_Alter_veri.tar.gz alone is sufficient (data repository)
    tarfile.open(f).extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
find = lambda n: sorted(glob.glob(os.path.join(W, '**', n), recursive=True), key=len)[0]
SS = open(find('alt_sum.txt')).read()
blk = SS.split('== U scan', 1)[1].split('\n==', 1)[0]
US = np.array([[float(x) for x in m] for m in re.findall(r'^\s+(\d+\.\d+)\s+([+-]\d+\.\d+)\s+([+-]\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s', blk, re.M)])
U, SINT, SNEAR, J2, J7 = US[:, 0], US[:, 1], US[:, 2], US[:, 4], US[:, 5]          # ueV, ueV, meV (J, S=2 convention)
S_HALF = float(re.search(r'^\s+S_half = d110 .*?=\s+(\S+) ueV', SS, re.M).group(1))
ORB = re.findall(r'^\s+(A|O\d)\s+.*?S_int\(P1\)\s+([+-][\d.]+) ueV.*?E\(neel\)-E\(neel,A\)\s+([+-][\d.]+) meV/Fe', SS, re.M)
J2N, J7N, DJX, DJXE = 0.46, 0.022, 11.0, 0.3
Ustar = np.interp(J2N, J2[::-1], U[::-1])
# ---- EFG ----
E = []
for l in open(find('efg_frame.txt')):
    m = re.match(r'^(\d\S*)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\(\s*(\S+)\s+(\S+)\s+(\S+)\)\s+([xyz])\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)', l)
    if m:
        g = m.groups(); E.append(dict(U=float(g[0]), m=int(g[1]), Vxx=float(g[2]), Vyy=float(g[3]), Vzz=float(g[4]), eta=float(g[5]),
                                      ax=np.array(g[6:9], float), c=g[9], Vcc=float(g[10]), dq=float(g[13])))
def cls(r):                                         # class by EFG signature (labels of the 6-atom m-scan at U = 4.51 eV)
    if r['c'] == 'z': return 'dx2-y2'
    if r['c'] == 'y': return '(dyz-dxz)'
    if r['Vzz'] < 0: return '-0.6dz2+0.8dxy'
    return 'ground' if abs(r['Vzz']) < 1.8 else '(dxz+dyz)'
for r in E: r['k'] = cls(r)
K = 0.080849                                      # 1/4 e2Q V per Ha/bohr^2 in cm/s
lines = ['# Fig. 2/4 data (Claude cell). U* = %.2f eV (J2 = %.2f meV)' % (Ustar, J2N)]
lines += ['U %.2f  S_int %+.2f  S_near %+.2f  J2 %.4f  S_int/J2 %.4f  (J7a+J7b)/J2 %.4f' % (u, s, n, j, s * 1e-3 / j, 2 * j7 / j) for u, s, n, j, j7 in zip(U, SINT, SNEAR, J2, J7)]
lines += ['S_half(U_LR) %+.2f ueV; J2-scaled %.2f; INS doublet fit %.1f(%.1f) ueV' % (S_HALF, S_HALF * J2N / J2[np.isclose(U, 4.51)][0], DJX, DJXE)]
lines += ['orbital %s  S_int %s ueV  E-E_A %s meV/Fe' % o for o in ORB]
for r in sorted(E, key=lambda r: (r['U'], r['k'])):
    lines.append('EFG U %.2f m %d %-15s 1/4e2QVcc %+.4f cm/s  dE_Q %+.3f mm/s  eta %.3f  c along %s' % (r['U'], r['m'], r['k'], K * r['Vcc'], r['dq'], r['eta'], r['c']))

# ---- Fig. 3 ----
QS, ETA = 0.285, 0.40; VCC42 = -(1 - ETA) / 2 * QS / np.sqrt(1 + ETA ** 2 / 3) / 2   # 4.2 K: -0.04165 cm/s
print('4.2 K reference eQV_cc/4 = %.5f cm/s' % VCC42)
order = ['ground', 'dx2-y2', '(dxz+dyz)', '(dyz-dxz)', '-0.6dz2+0.8dxy']; lab = ['ground', r'$x^2\!-\!y^2$', r'$xz\!+\!yz$', r'$yz\!-\!xz$', r'$-z^2\!+\!xy$']
r45 = {r['k']: r for r in E if r['U'] == 4.51}
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.9), dpi=200, gridspec_kw={'width_ratios': [1.1, 1.1, 1]})
xs = np.arange(len(order)); col = ['C2' if k == 'ground' else ('C3' if r45[k]['c'] != 'x' else 'C0') for k in order]
v = [K * r45[k]['Vcc'] for k in order]
ax[0].bar(xs, v, color=col, width=0.7); ax[0].axhspan(-0.0429, VCC42, color='k', alpha=0.25, lw=0); ax[0].axhline(0, color='k', lw=0.5)
for x, k, y in zip(xs, order, v): ax[0].text(x, 0.008 if y < 0 else y + 0.008, r'$c\parallel$' + r45[k]['c'], ha='center', fontsize=7.5)
ax[0].set_ylim(-0.11, 0.2); ax[0].set_ylabel(r'$eQV_{cc}/4$ (cm/s)'); ax[0].set_title('(a)', loc='left')
ax[1].bar(xs, [abs(r45[k]['dq']) / 10 for k in order], color=col, width=0.7); ax[1].axhline(QS, color='k', ls='--', lw=1)
ax[1].set_ylabel(r'$|\Delta E_Q|$ (cm/s)'); ax[1].set_title('(b)', loc='left')
for a in ax[:2]: a.set_xticks(xs, lab, rotation=35, ha='right', rotation_mode='anchor')
g = sorted([r for r in E if r['k'] == 'ground'], key=lambda r: r['U']); gu = [r['U'] for r in g]
ax[2].plot(gu, [K * r['Vcc'] / VCC42 for r in g], 'o-', color='C2', ms=4, label=r'$V_{cc}$')
ax[2].plot(gu, [abs(r['dq']) / 10 / QS for r in g], 's-', color='C0', ms=4, label=r'$|\Delta E_Q|$'); ax[2].plot(gu, [r['eta'] / 0.40 for r in g], '^-', color='C1', ms=4, label=r'$\eta$')
ax[2].axhline(1, color='k', lw=0.6); ax[2].axvline(Ustar, color='C2', lw=0.6, ls=':'); ax[2].set_ylim(0.25, 1.15); ax[2].set_xlabel('$U$ (eV)'); ax[2].set_ylabel('ground state / experiment')
ax[2].legend(loc='lower center', ncol=3, handlelength=1.4, columnspacing=0.8); ax[2].set_title('(c)', loc='left')
fig.tight_layout(w_pad=1.0); os.makedirs(os.path.join(DA, 'figs'), exist_ok=True)
for x in ('png', 'pdf'): fig.savefig(os.path.join(DA, 'figs', 'alt_fig3_efg.' + x), bbox_inches='tight')
plt.show(); print('->', os.path.join(DA, 'figs', 'alt_fig3_efg.png/.pdf'))
