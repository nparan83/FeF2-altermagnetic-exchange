# FeF2 altermagnet paper, Fig. 1. (a,b) Vertical sections of rutile FeF2 through a corner Fe ion, along [110] and [1-10] (horizontal:
# distance along the section, vertical: z), showing the two inequivalent seventh-neighbour paths of length 6.64 A:
#   J7a: linear Fe-F...F-Fe along the ion's own axial Fe-F bonds, in the z = 0 plane (the body-centre Fe sits c/2 above the F...F gap);
#   J7b: Fe-F-Fe'-F-Fe through the other-sublattice cation, whose axial bonds lie along [1-10] (F-Fe'-F = 180 deg).
# (c,d) The paired stripe configurations P1 and tauP1 of the R4 cell (a1 = a(1,-1,0), a2 = a(2,2,0)), viewed along c: tauP1 is P1
#   translated by tau = (1/2,1/2,1/2) onto the other sublattice (tau alone is not a symmetry). By the symmetry g = {C4z | tau},
#   E(tauP1) = E(C4z P1), so E(P1) - E(tauP1) keeps only terms odd under a 90-degree rotation of the pattern.
# Geometry: a = 4.6974 A, c = 3.3082 A, u = 0.30089 (production values, Ref. [JPCS]); patterns as in fef2_alt.py (ST, C4).
# One Colab cell; writes Research/DFT/FeF2_Alter/figs/alt_fig1_structure.png/.pdf
import os, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.lines import Line2D
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FEF2_ROOT', '.')
OUT = os.path.join(ROOT, 'Research/DFT/FeF2_Alter/figs'); os.makedirs(OUT, exist_ok=True)
a, c, u = 4.6974, 3.3082, 0.30089
CA, CB, CF, CJa, CJb = '#2166ac', '#b2182b', '#a6a6a6', '#1b9e77', '#d95f02'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans'})
# ---- atoms (Cartesian, A) ----
FB = [(u, u, 0.0), (-u, -u, 0.0), (0.5 + u, 0.5 - u, 0.5), (0.5 - u, 0.5 + u, 0.5)]
ATOMS = []
for i in range(-3, 4):
    for j in range(-3, 4):
        for k in range(-2, 3):
            ATOMS.append(('A', np.array([i * a, j * a, k * c]))); ATOMS.append(('B', np.array([(i + .5) * a, (j + .5) * a, (k + .5) * c])))
            for f in FB: ATOMS.append(('F', np.array([(i + f[0]) * a, (j + f[1]) * a, (k + f[2]) * c])))
def section(ax, t, title, path, colour, label):
    t = np.array(t, float) / np.linalg.norm(t); n = np.cross([0, 0, 1], t)
    sel = [(kind, r @ t, r[2]) for kind, r in ATOMS if abs(r @ n) < 0.2 and -1.2 < r @ t < 7.85 and -0.62 * c < r[2] < 0.62 * c]
    fe = [(x, z) for kind, x, z in sel if kind != 'F']; ff = [(x, z) for kind, x, z in sel if kind == 'F']
    for (x1, z1) in fe:                                                    # Fe-F bonds (< 2.2 A) inside the section
        for (x2, z2) in ff:
            if np.hypot(x1 - x2, z1 - z2) < 2.2: ax.plot([x1, x2], [z1, z2], color='0.55', lw=1.2, zorder=1, solid_capstyle='round')
    px, pz = zip(*path); ax.plot(px, pz, color=colour, lw=3.2, alpha=0.85, zorder=2, solid_capstyle='round', solid_joinstyle='round')
    for kind, x, z in sel:
        if kind == 'F': ax.add_patch(Circle((x, z), 0.30, fc=CF, ec='0.3', lw=0.5, zorder=3))
        else:
            ax.add_patch(Circle((x, z), 0.42, fc=CA if kind == 'A' else CB, ec='k', lw=0.6, zorder=4))
            ax.text(x, z, kind, ha='center', va='center', color='w', fontsize=6.5, fontweight='bold', zorder=5)
    ax.annotate('', xy=(6.643, -c / 2 - 0.75), xytext=(0, -c / 2 - 0.75), arrowprops=dict(arrowstyle='<->', color='k', lw=0.7))
    ax.text(3.32, -c / 2 - 0.92, r'$d_7 = %.2f$ Å' % (a * np.sqrt(2)), ha='center', va='top', fontsize=7)
    ax.text(3.32, 0.62 * c + 0.05, label, ha='center', va='bottom', color=colour, fontsize=9, fontweight='bold')
    ax.set_xlim(-1.2, 7.85); ax.set_ylim(-c / 2 - 1.45, 0.62 * c + 0.55); ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([-c / 2, 0, c / 2], ['$-c/2$', '0', '$c/2$']); ax.tick_params(length=2, labelsize=7)
    for sp in ('top', 'right', 'bottom'): ax.spines[sp].set_visible(False)
    ax.set_title(title, fontsize=8, loc='left')
d7 = a * np.sqrt(2); xf = u * d7; xe = (0.5 - u) * d7
fig = plt.figure(figsize=(7.2, 6.0), dpi=200); gs = fig.add_gridspec(2, 2, height_ratios=[0.82, 1.0], hspace=0.12, wspace=0.06)
section(fig.add_subplot(gs[0, 0]), [1, 1, 0], r'(a) section along [110]', [(0, 0), (xf, 0), (d7 - xf, 0), (d7, 0)], CJa,
        r'$J_{7a}$:  Fe–F$\cdots$F–Fe')
section(fig.add_subplot(gs[0, 1]), [1, -1, 0], r'(b) section along [1$\bar{1}$0]',
        [(0, 0), (xe, c / 2), (d7 / 2, c / 2), (d7 - xe, c / 2), (d7, 0)], CJb, r"$J_{7b}$:  Fe–F–Fe$'$–F–Fe")
# ---- (c,d) R4 stripe pair, view along c ----
a1, a2, F4 = np.array([1, -1]), np.array([2, 2]), (1, 1, -1, -1)
m_of = lambda i, j: (i + j) % 4        # R4 lattice vectors have i + j = 0 mod 4; cells (0,0),(1,0),(1,1),(2,1) carry m = 0..3
PAT = {'P1': lambda s, m: F4[m] if s == 0 else 1, 'tP1': lambda s, m: 1 if s == 0 else F4[m]}
AX2 = {0: np.array([1, 1]) / np.sqrt(2), 1: np.array([1, -1]) / np.sqrt(2)}
for col, (name, title) in enumerate((('P1', r'(c) $P1$: stripe on sublattice A'), ('tP1', r'(d) $\tau P1$: the same stripe on sublattice B'))):
    ax = fig.add_subplot(gs[1, col]); xr, yr = (-0.55, 4.55), (-2.05, 2.55)
    cell = np.array([[0, 0], a1, a1 + a2, a2, [0, 0]], float); ax.plot(cell[:, 0], cell[:, 1], color='k', lw=0.9, zorder=1)
    ax.fill(cell[:, 0], cell[:, 1], color='0.93', zorder=0)
    for i in range(-2, 7):
        for j in range(-3, 4):
            for s, off in ((0, 0.0), (1, 0.5)):
                x, y = i + off, j + off
                if not (xr[0] <= x <= xr[1] and yr[0] <= y <= yr[1]): continue
                sp = PAT[name](s, m_of(i, j)); cc = CA if s == 0 else CB; d = AX2[s] * 0.30
                ax.plot([x - d[0], x + d[0]], [y - d[1], y + d[1]], color=cc, lw=1.3, alpha=0.45, zorder=2, solid_capstyle='round')
                ax.add_patch(Circle((x, y), 0.15, fc=cc if sp > 0 else 'w', ec=cc, lw=1.2, zorder=3))
                ax.text(x, y + 0.005, '+' if sp > 0 else '−', ha='center', va='center', color='w' if sp > 0 else cc, fontsize=6.5, fontweight='bold', zorder=4)
    ax.text(0.62, -0.42, r'$\mathbf{a}_1$', fontsize=7.5); ax.text(0.78, 1.18, r'$\mathbf{a}_2$', fontsize=7.5)
    ax.set_xlim(xr[0] - 0.05, xr[1] + 0.05); ax.set_ylim(yr[0] - 0.05, yr[1] + 0.05); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=8, loc='left')
fig.add_artist(FancyArrowPatch((0.475, 0.34), (0.525, 0.34), transform=fig.transFigure, arrowstyle='-|>', mutation_scale=10, color='k', lw=0.9))
fig.text(0.5, 0.365, r'$\tau$', ha='center', fontsize=9)
for dx, dy, lab in ((0.03, 0, '[100]'), (0, 0.036, '[010]')):          # in-plane axes for (c,d), between the panels
    fig.add_artist(FancyArrowPatch((0.485, 0.17), (0.485 + dx, 0.17 + dy), transform=fig.transFigure, arrowstyle='-|>', mutation_scale=7, color='k', lw=0.6))
fig.text(0.519, 0.17, '[100]', va='center', fontsize=6); fig.text(0.485, 0.21, '[010]', ha='center', fontsize=6)
fig.text(0.5, 0.075, r'$\tau=(\frac{1}{2},\frac{1}{2},\frac{1}{2})$;  $g=\{C_{4z}|\tau\}$ gives $E(\tau P1)=E(C_{4z}P1)$;  '
         r'$E(P1)-E(\tau P1)=-32\,S_{\rm int}$ per cell,  $S_{\rm int}=\Delta(110)+2\Delta(111)+\dots$,  $\Delta=J_{7a}-J_{7b}$', ha='center', fontsize=6.8)
leg = [Line2D([], [], marker='o', ls='', ms=6, mfc=CA, mec='k', label='Fe A (corner)'), Line2D([], [], marker='o', ls='', ms=6, mfc=CB, mec='k', label='Fe B (body centre)'),
       Line2D([], [], marker='o', ls='', ms=4.5, mfc=CF, mec='0.3', label='F'), Line2D([], [], color='0.5', lw=1.3, label='Fe–F bond / axial direction'),
       Line2D([], [], marker='o', ls='', ms=6, mfc='0.3', mec='0.3', label='+ (filled) / − (open) spin')]
fig.legend(handles=leg, loc='lower center', ncol=5, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.02), handletextpad=0.3, columnspacing=1.0)
fig.subplots_adjust(left=0.05, right=0.99, top=0.96, bottom=0.11)
for x in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'alt_fig1_structure.' + x), bbox_inches='tight')
plt.show(); print('->', os.path.join(OUT, 'alt_fig1_structure.png/.pdf'))
