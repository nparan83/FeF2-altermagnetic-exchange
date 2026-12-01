# FeF2 altermagnet paper, Fig. 2: altermagnetic shell sums vs U. v3 (26.11.2026, referee revision): direct S_half(U) at U = 4.51, 6, 7 eV
#   (H, H6, H7 rows of alt_sum.txt in FeF2_Alter_veri.tar.gz), polarized INS (Smith et al. arXiv:2611.18182) added. One Colab cell.
# Inputs (Drive): Research/DFT/FeF2_Alter/FeF2_alt_C2.tar.gz (alt/alt_sum.txt), Research/DFT/FeF2/FeF2_veri_v10.tar.gz (fef2_J.dat),
#   Research/DFT/FeF2_Alter/FeF2_efg_sonuc_Uscan.tar.gz (only for alt_fig24_data.txt). Output: figs/alt_fig2_shells.png/.pdf, alt_fig24_data.txt.
#   + Research/DFT/FeF2_Alter/FeF2_Alter_veri.tar.gz (full data package, 25.11; its alt/alt_sum.txt with H6/H7 overrides the C2 copy).
# Experiment: J2 = 0.46 meV, (J7a+J7b) = 0.022(7) meV [Sears, Table I]; (J7a+J7b) = 0.016(4), J7a-J7b = 0.010(3) meV [Smith, Table I];
#   doublet fit of the Sears map dJ7 = 11.0(3) ueV (sears_doublet_fit.txt).
import os, re, glob, tarfile, numpy as np, matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8})
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FEF2_ROOT', '.')
DA = os.path.join(ROOT, 'Research/DFT/FeF2_Alter'); DF = os.path.join(ROOT, 'Research/DFT/FeF2'); W = '/tmp/fig24'; os.makedirs(W, exist_ok=True)
for f in (os.path.join(DA, 'FeF2_alt_C2.tar.gz'), os.path.join(DF, 'FeF2_veri_v10.tar.gz'), os.path.join(DA, 'FeF2_efg_sonuc_Uscan.tar.gz'), os.path.join(DA, 'FeF2_Alter_veri.tar.gz')):
    if not os.path.exists(f): print('missing (skipped):', f); continue
    tarfile.open(f).extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
find = lambda n: sorted(glob.glob(os.path.join(W, '**', n), recursive=True), key=len)[0]
SS = open(find('alt_sum.txt')).read()
blk = SS.split('== U scan', 1)[1].split('\n==', 1)[0]
US = np.array([[float(x) for x in m] for m in re.findall(r'^\s+(\d+\.\d+)\s+([+-]\d+\.\d+)\s+([+-]\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s', blk, re.M)])
U, SINT, SNEAR, J2, J7 = US[:, 0], US[:, 1], US[:, 2], US[:, 4], US[:, 5]          # ueV, ueV, meV (J, S=2 convention)
UH = {'H': 4.51, 'H6': 6.0, 'H7': 7.0}
SH = {UH[v]: float(s) for v, s in re.findall(r'^\s+(H\d?)\s+H1\s+dE =\s+\S+\s+S_half =\s+([+-][\d.]+) ueV', SS, re.M) if v in UH}
if len(SH) < 3: print('UYARI: S_half only at U =', sorted(SH), '-> FeF2_Alter_veri.tar.gz (25.11) missing in Drive?')
UHs = np.array(sorted(SH)); SHs = np.array([SH[u] for u in UHs]); S_HALF = SH[4.51]
ORB = re.findall(r'^\s+(A|O\d)\s+.*?S_int\(P1\)\s+([+-][\d.]+) ueV.*?E\(neel\)-E\(neel,A\)\s+([+-][\d.]+) meV/Fe', SS, re.M)
J2N, J7N, DJX, DJXE = 0.46, 0.022, 11.0, 0.3
J7S, DJS, DJSE = 0.016, 10.0, 3.0           # Smith et al. Table I (J7a+J7b, J7a-J7b): meV, ueV, ueV
Ustar = np.interp(J2N, J2[::-1], U[::-1]); J2H = np.interp(UHs, U, J2)
SHstar = np.interp(Ustar, UHs, SHs) if UHs[-1] > Ustar else np.nan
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
K = 0.080849                                        # eQV/4 per Ha/bohr^2 in cm/s (Q = 0.16 b)
lines = ['# Fig. 2/4 data (Claude cell). U* = %.2f eV (J2 = %.2f meV)' % (Ustar, J2N)]
lines += ['U %.2f  S_int %+.2f  S_near %+.2f  J2 %.4f  S_int/J2 %.4f  (J7a+J7b)/J2 %.4f' % (u, s, n, j, s * 1e-3 / j, 2 * j7 / j) for u, s, n, j, j7 in zip(U, SINT, SNEAR, J2, J7)]
lines += ['S_half U %.2f %+.2f ueV  S_half/J2 %.4f  S_half/S_int %.3f' % (u, s, s * 1e-3 / j, s / np.interp(u, U, SINT)) for u, s, j in zip(UHs, SHs, J2H)]
lines += ['S_half(U_LR) %+.2f ueV; J2-scaled %.2f; at U* (interp.) %.2f ueV; doublet fit %.1f(%.1f); polarized INS %.0f(%.0f) ueV' % (S_HALF, S_HALF * J2N / J2[np.isclose(U, 4.51)][0], SHstar, DJX, DJXE, DJS, DJSE)]
lines += ['ratio DFT/polarized: U_LR %.2f  J2-scaled %.2f  U* %.2f ;  DFT/doublet fit: %.2f %.2f %.2f' % (S_HALF / DJS, S_HALF * J2N / J2[np.isclose(U, 4.51)][0] / DJS, SHstar / DJS, S_HALF / DJX, S_HALF * J2N / J2[np.isclose(U, 4.51)][0] / DJX, SHstar / DJX)]
lines += ['orbital %s  S_int %s ueV  E-E_A %s meV/Fe' % o for o in ORB]
for r in sorted(E, key=lambda r: (r['U'], r['k'])):
    lines.append('EFG U %.2f m %d %-15s eQVcc/4 %+.4f cm/s  dE_Q %+.3f mm/s  eta %.3f  c along %s' % (r['U'], r['m'], r['k'], K * r['Vcc'], r['dq'], r['eta'], r['c']))
open(os.path.join(DA, 'alt_fig24_data.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
# ---- Fig. 2 ----
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7), dpi=200)
ax[0].plot(U, SINT, 'o-', color='C0', ms=4, label=r'$S_{\rm int}$ (stripe pair)'); ax[0].plot(U, SNEAR, 's--', color='C0', ms=4, mfc='none', label=r'$S_{\rm int}$ (near-Néel pair)')
ax[0].plot(UHs, SHs, 'D-', color='C3', ms=5, label=r'$S_{\rm half}$ (2c cell)')
ax[0].axhspan(DJS - DJSE, DJS + DJSE, color='0.85', lw=0); ax[0].axhspan(DJX - DJXE, DJX + DJXE, color='0.55', lw=0)
ax[0].text(2.95, DJS + DJSE + 0.3, 'polarized INS', fontsize=7.5, ha='left', va='bottom'); ax[0].text(2.95, DJX - DJXE - 0.4, 'doublet fit', fontsize=7.5, ha='left', va='top')
ax[0].axvline(4.51, color='k', lw=0.6, ls=':'); ax[0].axvline(Ustar, color='C2', lw=0.6, ls=':')
ax[0].text(4.56, 1.0, r'$U_{\rm LR}$', fontsize=8); ax[0].text(Ustar + 0.05, 1.0, r'$U^*$', fontsize=8, color='C2')
ax[0].set_xlabel('$U$ (eV)'); ax[0].set_ylabel(r'$J_{7a}-J_{7b}$ shell sum ($\mu$eV)'); ax[0].set_xlim(2.85, 7.15); ax[0].set_ylim(0, 40); ax[0].legend(loc='upper right', handlelength=1.6, borderaxespad=0.3); ax[0].set_title('(a)', loc='left')
ax[1].plot(U, SINT * 1e-3 / J2, 'o-', color='C0', ms=4, label=r'$S_{\rm int}/J_2$ (DFT)'); ax[1].plot(UHs, SHs * 1e-3 / J2H, 'D-', color='C3', ms=4, label=r'$S_{\rm half}/J_2$ (DFT)'); ax[1].plot(U, 2 * J7 / J2, '^-', color='C1', ms=4, label=r'$(J_{7a}+J_{7b})/J_2$ (DFT)')
ax[1].axhline(J7N / J2N, color='C1', ls='--', lw=1, label=r'$(J_{7a}+J_{7b})/J_2$, Sears'); ax[1].axhline(J7S / J2N, color='C1', ls=':', lw=1.2, label=r'$(J_{7a}+J_{7b})/J_2$, Smith')
ax[1].axhline(DJS * 1e-3 / J2N, color='C3', ls=':', lw=1.2, label=r'$(J_{7a}-J_{7b})/J_2$, Smith')
ax[1].set_xlabel('$U$ (eV)'); ax[1].set_ylabel('ratio to $J_2$'); ax[1].set_ylim(0, 0.062); ax[1].legend(loc='lower center', ncol=2, fontsize=6.8, handlelength=1.6, columnspacing=1.0); ax[1].set_title('(b)', loc='left')
fig.tight_layout(w_pad=1.5); os.makedirs(os.path.join(DA, 'figs'), exist_ok=True)
for x in ('png', 'pdf'): fig.savefig(os.path.join(DA, 'figs', 'alt_fig2_shells.' + x), bbox_inches='tight')
plt.show(); print('->', os.path.join(DA, 'figs', 'alt_fig2_shells.png/.pdf'))
