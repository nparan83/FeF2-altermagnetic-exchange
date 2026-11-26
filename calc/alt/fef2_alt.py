# fef2_alt.py v3 - FeF2 altermagnetic exchange: symmetry-paired collinear configurations (no fit).
# Cells (Cartesian axes = crystal axes, so the production orbital targets v3_U<U>/orb_target.dat apply unchanged):
#   R4 (24 atoms, 8 Fe):  a1 = a(1,-1,0), a2 = a(2,2,0), a3 = c(0,0,1)
#   R8 (48 atoms, 16 Fe): same with a3 = c(0,0,2)
# Sublattice A = cell corner (axial F along [110]), B = body centre (axial F along [1-10]); m = n1 + n2.
# Pair (C, tau C): tau = (1/2,1/2,1/2) moves the pattern to the other sublattice. By the crystal symmetry
# {C4z | tau}, E(C) - E(tau C) keeps only terms odd under a 90-degree rotation of the pattern.
#   d(1,1,n) = J_FF - J_perp of the shell with bond (1,1,n) [n = 0: J7, 6.64 A; n = 1: 7.42 A; n = 2: 9.38 A ...];
#   J_FF = bond parallel to the own axial Fe-F direction (linear Fe-F...F-Fe) = J7a of Sears et al. (Fig. 1(d)),
#   J_perp = via the other-sublattice cation (F-Fe-F 180 deg) = J7b.  S = 2, J in the S = 2 convention, meV/cell.
#   Integer-L sum   S_int  = d110 + 2 d111 + 2 d112 + ...   (stripe pair P1/tP1 in R4: dE = -32 S_int;
#                                                            near-Neel nA/nB in R4: dE = -16 S_int; I1/tI1 in R8: -64 S_int)
#   Half-integer-L  S_half = d110 - 2 d111 + 2 d112 - ...   (H1/tH1 in R8: dE = -64 S_half)
#   LSWT chiral splitting (J7 family only): 4 S |sin(kx a) sin(ky a)| |sum_n d(1,1,n) cos(n kz c)|,
#   peak at (1/4,1/4,L): 8 |S_int| (L integer), 8 |S_half| (L half-integer; Sears et al. measured along (H,H,1.5)).
# Checks: E(P1s) = E(P1) and E(ZA) = E(ZB) exactly (symmetry); dE(I1,R8) = 2 dE(P1,R4) (commensurate k and FFT);
#   Heisenberg consistency 2 dE(nA-nB) = dE(P1-tP1).
# Discretisation adds no spurious [110]/[1-10] anisotropy: k = 2M x M x KC/NZ (C4-invariant square point set),
#   FFT nr2 = 2 nr1, nr1 even, nr2 % 4 == 0, nr3 even, nr3(R8) = 2 nr3(R4).
# Per-Fe species with the starting eigenvector per Fe from a probe (1 SCF iteration), as fef2_pa.py.
# Usage (paths relative to this file: ROOT = parent of alt/):
#   python3 fef2_alt.py run DIR [names]   generate + probe + full run + orbital check (variant from DIR name)
#   python3 fef2_alt.py orb               O1/O2 pre-check: excited orbital classes of v3_U4.51/orb_target.dat
#   python3 fef2_alt.py sum               all variants: energies, pairs, nulls, verdict, U scan, L dependence -> alt_sum.txt
# Variants: A (R4, U 4.51, k 4x2x8, 90/1080 Ry, conv 1e-10, beta 0.3), k6, e110, c12 (noise tests),
#   U3 U4 U5 U6 U7 (R4, U = 3..7 eV, targets v3_U<U>.0), H (R8, U 4.51, k 4x2x4),
#   O1 O2 (R4, U 4.51, every Fe in the 1st / 2nd excited minority-orbital class of the c111_ud m-scan; orbital test).
#   Excited-class targets: the 'other' lines of v3_U<U>/orb_target.dat (vector of the corner Fe, order z2 xz yz x2-y2 xy),
#   distinct classes (|overlap| < 0.95) in order of energy; body-centre Fe = C4z image (z2, yz, -xz, -(x2-y2), -xy).
#   Overrides for tests: ALT_ECUT="w,r", ALT_M, ALT_KC, ALT_CONV, ALT_U.
# ASCII only. numpy only.
import sys, os, re, math, shutil, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
RY = 13605.693122994; BOHR = 0.529177210903
A, C = 4.6974, 3.3082
PSF = {"Fe": "Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "F": "F.pbe-n-kjpaw_psl.0.1.UPF"}
src = open(os.path.join(ROOT, "fef2_fit.py")).read(); exec(src[src.index("def parse"):src.index("def sublat")])
C4 = [(0, 0), (1, 0), (1, 1), (2, 1)]                                # in-plane cells of R4, m = n1 + n2 = 0..3
F4 = (1, 1, -1, -1)
def T(a, b): return lambda s, m, z: (a, b)[s][m]                     # n3-independent pattern from tuples
ST = {"neel": T((1, 1, 1, 1), (-1, -1, -1, -1)),
      "P1":   T(F4, (1, 1, 1, 1)),
      "tP1":  T((1, 1, 1, 1), F4),
      "P1s":  T((-1, 1, 1, -1), (1, 1, 1, 1)),                        # P1 translated by (1,0,0): E must equal E(P1)
      "P2":   T(F4, (1, -1, 1, -1)),
      "tP2":  T((1, -1, 1, -1), F4),
      "ZA":   T((1, -1, 1, -1), (1, 1, 1, 1)),                        # (-1)^m is C4-invariant: E(ZA) = E(ZB) exactly
      "ZB":   T((1, 1, 1, 1), (1, -1, 1, -1)),
      "nA":   T((-1, 1, 1, 1), (-1, -1, -1, -1)),                     # Neel with one A spin flipped
      "nB":   T((1, 1, 1, 1), (1, -1, -1, -1)),                       # = tau(nA) up to a global flip
      "I1":   T(F4, (1, 1, 1, 1)),                                    # R8: P1 repeated along c (integer L)
      "tI1":  T((1, 1, 1, 1), F4),
      "H1":   lambda s, m, z: F4[m] * (-1) ** z if s == 0 else 1,     # R8: stripe x (-1)^n3 (half-integer L)
      "tH1":  lambda s, m, z: F4[m] * (-1) ** z if s == 1 else 1}
BASE = dict(NZ=1, M=2, KC=8, ECUT=(90, 1080), CONV="1.0d-10", BETA="0.3", U="4.51")
VAR = {"A": dict(BASE, NAMES="neel P1 tP1 P1s P2 tP2 nA nB ZA ZB"),
       "k6": dict(BASE, M=3, KC=10, NAMES="P1 tP1"),
       "e110": dict(BASE, ECUT=(110, 1320), NAMES="P1 tP1"),
       "c12": dict(BASE, CONV="1.0d-12", BETA="0.2", NAMES="P1 tP1"),
       "H": dict(BASE, NZ=2, NAMES="I1 tI1 H1 tH1")}
for u in (3, 4, 5, 6, 7): VAR["U%d" % u] = dict(BASE, U="%d.0" % u, NAMES="neel P1 tP1 nA nB")
for u in (6, 7): VAR["H%d" % u] = dict(BASE, NZ=2, U="%d.0" % u, NAMES="H1 tH1")   # referee: S_half near U*
VAR["O1"] = dict(BASE, ORB=1, NAMES="neel P1 tP1 nA nB ZA ZB")
VAR["O2"] = dict(BASE, ORB=2, NAMES="neel P1 tP1 nA nB")

def variant(d):
    v = dict(VAR[os.path.basename(os.path.abspath(d))])
    if os.environ.get("ALT_ECUT"): v["ECUT"] = tuple(int(x) for x in os.environ["ALT_ECUT"].split(","))
    for k, f in (("M", int), ("KC", int)):
        if os.environ.get("ALT_" + k): v[k] = f(os.environ["ALT_" + k])
    if os.environ.get("ALT_CONV"): v["CONV"] = os.environ["ALT_CONV"]
    if os.environ.get("ALT_U"): v["U"] = os.environ["ALT_U"]
    assert v["KC"] % v["NZ"] == 0, "KC must be divisible by NZ"
    return v

def lat(nz): return np.array([[1, -1, 0], [2, 2, 0], [0, 0, nz]], float)
def cells(nz): return [(n1, n2, z) for z in range(nz) for n1, n2 in C4]

def good(n):
    for p in (2, 3, 5):
        while n % p == 0: n //= p
    return n == 1

def fft(ecut, nz):
    # R4 grid: QE minimum nr >= 2 floor(|a_i| sqrt(ecut) / 2 pi) + 1 (bohr) + symmetry constraints; R8: nr3 x 2
    L = [np.linalg.norm(lat(1)[i] * (A, A, C)) / BOHR for i in range(3)]
    mn = [2 * int(l * math.sqrt(ecut) / (2 * math.pi)) + 1 for l in L]
    n1 = max(mn[0], (mn[1] + 1) // 2)
    while not (n1 % 2 == 0 and good(n1) and good(2 * n1)): n1 += 1
    n3 = mn[2]
    while not (n3 % 2 == 0 and good(n3) and good(n3 * nz)): n3 += 1
    return n1, 2 * n1, n3 * nz

def sites(u, nz):
    fe, f = [], []
    for s in (0, 1):
        for n1, n2, z in cells(nz):
            fe.append((s, (n1 + n2) % 4, z, np.array((n1, n2, z), float) + (0.5 if s else 0.0)))
    for n1, n2, z in cells(nz):
        for q in ((u, u, 0), (-u, -u, 0), (0.5 + u, 0.5 - u, 0.5), (0.5 - u, 0.5 + u, 0.5)):
            f.append(np.array((n1, n2, z), float) + np.array(q))
    return fe, f

def spins(name, nz, u=0.30089): return [ST[name](s, m, z) for s, m, z, p in sites(u, nz)[0]]

def write(d, name, code, v, u, tag="", maxstep=300):
    nz = v["NZ"]; fe, fpos = sites(u, nz); LT = lat(nz); Li = np.linalg.inv(LT); n = name + tag; nfe = len(fe)
    sp = spins(name, nz, u); ecw, ecr = v["ECUT"]; nr = fft(ecr, nz); nrs = fft(4 * ecw, nz)
    # species: one per Fe in R4 (as the pilot); in R8 (QE 7.2 allows at most 10 species) one per (spin, m) pair,
    # with nosym so that every configuration of the cell uses the same k set whatever its species labels
    keys = [(i,) for i in range(nfe)] if nfe <= 9 else [(sg, cd) for sg, cd in zip(sp, code)]
    uk = sorted(set(keys), key=lambda k: keys.index(k)); spc = [uk.index(k) + 1 for k in keys]
    if len(uk) > 9: raise SystemExit("### too many (spin, m) species: %d" % len(uk))
    L = ["&CONTROL", "  calculation = 'scf'", "  prefix = '%s'" % n, "  outdir = './tmp_%s_U%s'" % (n, v["U"]),
         "  pseudo_dir = '%s'" % os.path.join(ROOT, "pseudo"), "  verbosity = 'high'", "/",
         "&SYSTEM", "  ibrav = 0", "  nat = %d" % (3 * nfe), "  ntyp = %d" % (len(uk) + 1), "  ecutwfc = %d" % ecw,
         "  ecutrho = %d" % ecr, "  nspin = 2", "  nr1 = %d" % nr[0], "  nr2 = %d" % nr[1], "  nr3 = %d" % nr[2],
         "  nr1s = %d" % nrs[0], "  nr2s = %d" % nrs[1], "  nr3s = %d" % nrs[2]]
    if nfe > 9: L.append("  nosym = .true.")
    for k, ky in enumerate(uk):
        i = keys.index(ky); sg = sp[i]
        L.append("  starting_magnetization(%d) = %s" % (k + 1, "0.8" if sg > 0 else "-0.8"))
        for m in range(1, 6):
            L.append("  starting_ns_eigenvalue(%d,%d,%d) = %s" % (m, 2 if sg > 0 else 1, k + 1, "1.0" if m == code[i] else "0.0"))
    L += ["  starting_magnetization(%d) = 0.0" % (len(uk) + 1), "  occupations = 'smearing'", "  smearing = 'mv'", "  degauss = 0.005", "/",
          "&ELECTRONS", "  startingwfc = 'atomic'", "  conv_thr = %s" % v["CONV"], "  mixing_beta = %s" % v["BETA"],
          "  electron_maxstep = %d" % maxstep, "/", "ATOMIC_SPECIES"]
    L += ["Fe%d 55.845 %s" % (k + 1, PSF["Fe"]) for k in range(len(uk))] + ["F 18.998 %s" % PSF["F"], "CELL_PARAMETERS angstrom"]
    L += ["%14.8f %14.8f %14.8f" % tuple(LT[i] * (A, A, C)) for i in range(3)] + ["ATOMIC_POSITIONS crystal"]
    for i, (s, m, z, p) in enumerate(fe): L.append("Fe%-2d %14.10f %14.10f %14.10f" % ((spc[i],) + tuple((p @ Li) % 1.0)))
    for p in fpos: L.append("F    %14.10f %14.10f %14.10f" % tuple((p @ Li) % 1.0))
    L += ["K_POINTS automatic", "%d %d %d 0 0 0" % (2 * v["M"], v["M"], v["KC"] // nz), "HUBBARD ortho-atomic"]
    L += ["U Fe%d-3d %s" % (k + 1, v["U"]) for k in range(len(uk))]
    open(os.path.join(d, n + ".in"), "w").write("\n".join(L) + "\n"); return n

def C4z(v): return np.array([v[0], v[2], -v[1], -v[3], -v[4]])

def classes(U):
    # excited minority-orbital classes of the c111_ud m-scan (comment lines of orb_target.dat), lowest energy first
    out = []
    for l in open(os.path.join(ROOT, "v3_U%s" % U, "orb_target.dat")):
        m = re.match(r"#\s*m=(\d)\s+E-Emin =\s*(-?[\d.]+) meV/Fe\s+mag\s+(\S+)\s+other\s+vec\s+(.*)$", l.strip())
        if not m: continue
        v = np.array(m.group(4).split()[:5], float); v /= np.linalg.norm(v)
        if all(abs(v @ w) < 0.95 for e, w in out): out.append((float(m.group(2)), v))
    return sorted(out, key=lambda x: x[0])

def target(v):
    if not v.get("ORB"):
        return {int(l.split()[1]): np.array(l.split()[2:7], float) for l in open(os.path.join(ROOT, "v3_U%s" % v["U"], "orb_target.dat")) if l.startswith("sub")}
    cl = classes(v["U"])
    if len(cl) < v["ORB"]: raise SystemExit("### orb_target.dat has only %d excited classes (needed %d)" % (len(cl), v["ORB"]))
    e, w = cl[v["ORB"] - 1]
    # the comment-line vectors are those of atom 1 of c111_ud; check that atom 1 is sub 0 by comparing the 'target' line with the sub lines
    f = os.path.join(ROOT, "v3_U%s" % v["U"], "orb_target.dat"); ref = {}
    for l in open(f):
        if l.startswith("sub"): ref[int(l.split()[1])] = np.array(l.split()[2:7], float)
        mt = re.match(r"#\s*m=\d\s+E-Emin =.*\starget\s+vec\s+(.*)$", l.strip())
        if mt and "t" not in ref: ref["t"] = np.array(mt.group(1).split()[:5], float)
    if "t" in ref and abs(ref["t"] @ ref[1]) > abs(ref["t"] @ ref[0]) + 0.05:      # atom 1 belongs to sub 1
        return {0: np.array([w[0], -w[2], w[1], -w[3], -w[4]]), 1: w}           # sub 0 = C4z^-1 image
    return {0: w, 1: C4z(w)}

def overlaps(fo, v):
    nfe = 8 * v["NZ"]; sub = [0] * (nfe // 2) + [1] * (nfe // 2)     # input order: all A, then all B
    if not os.path.exists(fo): return None, []
    r = parse(fo); ref = target(v)
    if len(r["atoms"]) != nfe: return r, [0.0] * nfe
    return r, [abs(float(np.dot(a["minvec"], ref[s]))) for a, s in zip(r["atoms"], sub)]

def ok(r, ov): return r is not None and r["conv"] and r["done"] and len(ov) > 0 and min(ov) > 0.95

def sh(d, cmd): subprocess.run(["bash", "-c", ". %s/fef2_run.sh && cd %s && %s" % (ROOT, d, cmd)], check=False)

def probe(d, name, v, u):
    # ns after SCF iteration 1 (before "Modifying starting ns") holds the eigenvectors that starting_ns_eigenvalue
    # indexes; per Fe the minority eigenvector closest to the target -> m (best and second best)
    nfe = 8 * v["NZ"]; sub = [0] * (nfe // 2) + [1] * (nfe // 2)
    p = write(d, name, [1] * nfe, v, u, tag="_probe", maxstep=1); fo = os.path.join(d, p + ".out")
    if not (os.path.exists(fo) and "Modifying starting ns" in open(fo).read()):
        sh(d, "$MPIRUN pw.x -nk $NK -in %s.in > %s.out 2>&1; rm -rf tmp_%s_U*" % (p, p, p))
    o = open(fo).read(); i = o.find("iteration #  1 "); j = o.find("Modifying starting ns", i)
    if i < 0 or j < 0: return None, None, None
    ref = target(v); best, second, bov = [], [], []
    for a, s in zip(re.split(r"-+ ATOM\s+\d+ -+", o[i:j])[1:], sub):
        tr = re.search(r"\(up, down, total\) =\s+(\S+)\s+(\S+)", a); up, dn = float(tr.group(1)), float(tr.group(2))
        blk = re.split(r"SPIN\s+\d", a)[1:3][1 if up > dn else 0]
        ev = blk.split("eigenvalues:")[1].split("eigenvectors")[0].split()
        vec = np.array(blk.split("(columns):")[1].split("occupation")[0].split(), float).reshape(len(ev), len(ev))
        ov = np.abs(ref[s] @ vec); srt = np.argsort(-ov)
        best.append(int(srt[0]) + 1); second.append(int(srt[1]) + 1); bov.append(float(ov[srt[0]]))
    return best, second, bov

def run(d, names):
    os.makedirs(d, exist_ok=True); v = variant(d); u = float(open(os.path.join(ROOT, "u_relaxed_v3.txt")).read()); nz = v["NZ"]
    open(os.path.join(d, "alt_info.txt"), "w").write("variant %s cell R%d U %s u %.10f ecut %d/%d k %d %d %d nr %s nrs %s conv %s beta %s\n" % (
        os.path.basename(os.path.abspath(d)), 4 * nz, v["U"], u, v["ECUT"][0], v["ECUT"][1], 2 * v["M"], v["M"], v["KC"] // nz,
        "%d %d %d" % fft(v["ECUT"][1], nz), "%d %d %d" % fft(4 * v["ECUT"][0], nz), v["CONV"], v["BETA"]) +
        ("orbital class %d (c111_ud E-Emin %.2f meV/Fe): sub0 %s  sub1 %s\n" % (v["ORB"], classes(v["U"])[v["ORB"] - 1][0],
         " ".join("%.3f" % x for x in target(v)[0]), " ".join("%.3f" % x for x in target(v)[1])) if v.get("ORB") else ""))
    log = open(os.path.join(d, "alt_codes.txt"), "a")
    for name in names or v["NAMES"].split():
        fo = os.path.join(d, name + ".out")
        if ok(*overlaps(fo, v)): print("ok   %s/%s" % (d, name), flush=True); continue
        best, second, bov = probe(d, name, v, u)
        if best is None: print("ALT_FAIL %s/%s probe" % (d, name), flush=True); log.write("%s probe failed\n" % name); continue
        log.write("%s probe best %s second %s ov %s\n" % (name, "".join(map(str, best)), "".join(map(str, second)), " ".join("%.2f" % x for x in bov)))
        write(d, name, best, v, u); sh(d, "run_one %s" % name); r, ov = overlaps(fo, v)
        log.write("%s r1 code %s conv %d ov %s\n" % (name, "".join(map(str, best)), int(bool(r and r["conv"])), " ".join("%.2f" % x for x in ov)))
        if not ok(r, ov):                                             # one fallback: failing Fe -> second-best m
            c2 = [s2 if (not ov or o <= 0.95) else b for b, s2, o in zip(best, second, ov or [0] * len(best))]
            if os.path.exists(fo): shutil.move(fo, os.path.join(d, name + "_r1.out"))
            n2 = write(d, name, c2, v, u, tag="_r2"); sh(d, "run_one %s" % n2); r, ov = overlaps(os.path.join(d, n2 + ".out"), v)
            log.write("%s r2 code %s conv %d ov %s\n" % (name, "".join(map(str, c2)), int(bool(r and r["conv"])), " ".join("%.2f" % x for x in ov)))
            if ok(r, ov): shutil.copy(os.path.join(d, n2 + ".out"), fo)
        log.flush(); print("%s %s/%s" % ("fix " if ok(*overlaps(fo, v)) else "ALT_FAIL", d, name), flush=True)

def bonds(name, nz, u=0.30089, rmax=7.5):
    # bond sums per cell, sum over bonds sigma_i sigma_j: shells 1..6 by distance; the (1,1,0) and (1,1,1) shells
    # split into FF (bond parallel to the own axial direction) and P (perpendicular): keys 7FF 7P 8FF 8P
    fe, _ = sites(u, nz); sp = spins(name, nz, u); P = [p * (A, A, C) for s, m, z, p in fe]; TT = lat(nz) * (A, A, C)
    DSH = {1: 3.308, 2: 3.711, 3: 4.697, 4: 5.745, 5: 5.971, 6: 6.616, 7: 6.643, 8: 7.421}
    c = {k: 0.0 for k in (1, 2, 3, 4, 5, 6, "7FF", "7P", "8FF", "8P")}
    rng = [(x, y, z) for x in range(-3, 4) for y in range(-3, 4) for z in range(-4, 5)]
    for i in range(len(fe)):
        for j in range(len(fe)):
            for t in rng:
                dv = P[j] + np.array(t) @ TT - P[i]; r = np.linalg.norm(dv)
                if r < 1e-6 or r > rmax: continue
                for n, dd in DSH.items():
                    if abs(r - dd) < 0.02:
                        if n >= 7:
                            ax = np.array([1, 1, 0]) if fe[i][0] == 0 else np.array([1, -1, 0])
                            n = "%d%s" % (n, "FF" if abs(abs(dv[:2] @ ax[:2]) / (np.linalg.norm(dv[:2]) * math.sqrt(2)) - 1) < 1e-6 else "P")
                        c[n] += 0.5 * sp[i] * sp[j]
    return c

def wall(t):
    m = re.findall(r"PWSCF\s*:.*CPU\s+(.*?)\s*WALL", t); s = 0.0
    if m:
        for x, uu in re.findall(r"([\d.]+)\s*([dhms])", m[-1]): s += float(x) * {"d": 86400, "h": 3600, "m": 60, "s": 1}[uu]
    return s

def jdat(U):
    f = os.path.join(ROOT, "fef2_J.dat"); J = {}
    if os.path.exists(f):
        for l in open(f):
            w = l.split()
            if len(w) > 1 and w[1] == "B_J1-J4+J7" and abs(float(w[0]) - float(U)) < 1e-6:
                J = {int(k[1]): float(x) for k, x in re.findall(r"(J\d)=(-?[\d.]+)\(", l)}  # J*S^2 (meV)
    return J

def summary():
    out = []; P = lambda *a: out.append(" ".join(str(x) for x in a))
    E, Wt, info = {}, {}, {}
    P("# fef2_alt sum v2. E per cell; dE = E(C) - E(tau C) [meV/cell]; S = 2; J in the S = 2 convention; Sears labels:")
    P("#   J7a = FF path (linear Fe-F...F-Fe), J7b = perp path. S_int = d110 + 2 d111 + ... = -dE(P1)/32 = -dE(nA-nB)/16;")
    P("#   S_half = d110 - 2 d111 + ... = -dE(H1)/64.  LSWT peak chiral splitting at (1/4,1/4,L): 8|S_int| (L integer),")
    P("#   8|S_half| (L half-integer).  Sears et al. (H,H,1.5): |J7a - J7b| = 5 ueV illustrative (no error bar) <-> 40 ueV.")
    for vn in VAR:
        d = os.path.join(HERE, vn)
        if not os.path.isdir(d): continue
        v = variant(d)
        P("== %s  %s" % (vn, open(os.path.join(d, "alt_info.txt")).read().strip() if os.path.exists(os.path.join(d, "alt_info.txt")) else ""))
        Wt[vn] = sum(wall(open(os.path.join(d, f)).read()) for f in os.listdir(d) if f.endswith(".out"))
        for name in VAR[vn]["NAMES"].split():
            fo = os.path.join(d, name + ".out"); r, ov = overlaps(fo, v)
            if r is None: P("   %-5s missing" % name); continue
            it = re.findall(r"convergence has been achieved in\s+(\d+) iterations", open(fo).read())
            mg = [abs(a["mag"]) for a in r["atoms"]]
            P("   %-5s E = %18.8f Ry  conv %d  it %s  min ov %.4f  |m| %s  -TS %s Ry  %s" % (name, r["E"] or 0, int(r["conv"] and r["done"]), it[-1] if it else "-",
              min(ov) if ov else 0, "%.3f-%.3f" % (min(mg), max(mg)) if mg else "-", r["TS"], "OK" if ok(r, ov) else "NOT USABLE"))
            if ok(r, ov): E[(vn, name)] = r["E"] * RY
    dE = {}
    for (vn, a), b in (((vn, c), "t" + c) for vn in VAR for c in ("P1", "P2", "I1", "H1")):
        if (vn, a) in E and (vn, b) in E: dE[(vn, a)] = E[(vn, a)] - E[(vn, b)]
    for vn in VAR:
        if (vn, "nA") in E and (vn, "nB") in E: dE[(vn, "near")] = E[(vn, "nA")] - E[(vn, "nB")]
    DIV = {"P1": 32, "P2": 32, "near": 16, "I1": 64, "H1": 64}
    P("\n== pair differences: dE (meV/cell) and the shell sum it measures (ueV)")
    for (vn, c), x in sorted(dE.items()):
        P("   %-5s %-4s dE = %+9.4f   %s = %+8.2f ueV   peak splitting %6.1f ueV" % (vn, c, x, "S_half" if c == "H1" else "S_int ",
          -x / DIV[c] * 1000, abs(x / DIV[c]) * 8000))
    d0 = E[("A", "P1s")] - E[("A", "P1")] if ("A", "P1") in E and ("A", "P1s") in E else None
    dz = E[("A", "ZA")] - E[("A", "ZB")] if ("A", "ZA") in E and ("A", "ZB") in E else None
    if d0 is not None: P("   null (translation)  E(P1s) - E(P1) = %+9.4f meV/cell" % d0)
    if dz is not None: P("   null (symmetry)     E(ZA) - E(ZB)  = %+9.4f meV/cell" % dz)
    if ("A", "neel") in E:
        J = jdat("4.51"); cn = bonds("neel", 1)
        P("\n== E(config) - E(neel) per Fe (meV), variant A: DFT vs Heisenberg model of the production fit (U 4.51, J7 averaged)")
        for name in [n for n in VAR["A"]["NAMES"].split() if n != "neel"]:
            if ("A", name) not in E: continue
            c = bonds(name, 1); dft = (E[("A", name)] - E[("A", "neel")]) / 8
            mod = sum(J.get(n, 0.0) * (c[n] - cn[n]) for n in (1, 2, 3, 4)) + J.get(7, 0.0) * (c["7FF"] + c["7P"] - cn["7FF"] - cn["7P"])
            P("   %-5s DFT %9.3f  model %9.3f  diff %+7.3f" % (name, dft, mod / 8, dft - mod / 8))
    P("\n== pilot verdict (durum_FeF2_altermanyet.md section 4b)")
    if ("A", "P1") in dE:
        x = dE[("A", "P1")]; var = [abs(dE[(vn, "P1")] - x) for vn in ("k6", "e110", "c12") if (vn, "P1") in dE]
        dp = max(var) if var else float("nan"); dm = abs(dE[("A", "P2")] - x) if ("A", "P2") in dE else float("nan")
        noise = max(abs(d0) if d0 is not None else 0.0, abs(dz) if dz is not None else 0.0, dp if var else 0.0)
        sgn = all(np.sign(dE[(vn, "P1")]) == np.sign(x) for vn in VAR if (vn, "P1") in dE)
        hz = abs(dE[("A", "near")] * 2 - x) if ("A", "near") in dE else float("nan")
        res = (len(var) == 3 and d0 is not None and dz is not None and abs(x) > 5 * noise and dm < 0.3 * abs(x) and sgn)
        P("   dE(A,P1) %+.4f  noise %.4f  |P1-P2| %.4f  Heisenberg |2dE(near)-dE(P1)| %.4f  sign stable %s  S/N %.0f -> %s" % (
          x, noise, dm, hz, sgn, abs(x) / noise if noise > 0 else float("inf"), "RESOLVED" if res else "NOT RESOLVED / INCOMPLETE"))
    UV = [("U%d" % u, "%d.0" % u) for u in (3, 4)] + [("A", "4.51")] + [("U%d" % u, "%d.0" % u) for u in (5, 6, 7)]
    if any((vn, "P1") in dE for vn, U in UV if vn != "A"):
        P("\n== U scan (R4): S_int from stripe and near-Neel pairs; production-fit J2, (J7a+J7b)/2 = J7avg (fef2_J.dat, J(S=2))")
        P("   U     S_int(P1)  S_int(near)  near/P1   J2      J7avg   S_int/J2  S_int/J7avg   E(P1)-E(neel) DFT/model per Fe")
        for vn, U in UV:
            if (vn, "P1") not in dE: continue
            si = -dE[(vn, "P1")] / 32; sn = -dE[(vn, "near")] / 16 if (vn, "near") in dE else float("nan")
            J = jdat(U); j2 = J.get(2, float("nan")) / 4; j7 = J.get(7, float("nan")) / 4; dm = "-"
            if (vn, "neel") in E:
                c = bonds("P1", 1); cn = bonds("neel", 1)
                mod = sum(J.get(n, 0.0) * (c[n] - cn[n]) for n in (1, 2, 3, 4)) + J.get(7, 0.0) * (c["7FF"] + c["7P"] - cn["7FF"] - cn["7P"])
                dm = "%.3f / %.3f" % ((E[(vn, "P1")] - E[(vn, "neel")]) / 8, mod / 8)
            P("   %-5s %+8.2f   %+8.2f    %6.3f   %.4f  %.4f   %.4f    %.3f      %s" % (U, si * 1000, sn * 1000, sn / si, j2, j7, si / j2, si / j7, dm))
    if ("H", "I1") in dE and ("H", "H1") in dE:
        si8 = -dE[("H", "I1")] / 64; sh8 = -dE[("H", "H1")] / 64
        P("\n== L dependence (R8, U 4.51)")
        if ("A", "P1") in dE:
            si4 = -dE[("A", "P1")] / 32
            P("   commensurability check: S_int(R8, I1) = %+.3f ueV vs S_int(R4, P1) = %+.3f ueV  (diff %+.3f ueV; must be ~0)" % (si8 * 1e3, si4 * 1e3, (si8 - si4) * 1e3))
        P("   S_int  = d110 + 2 d111 + 2 d112 ... = %+8.2f ueV  -> peak splitting (1/4,1/4,1)   %6.1f ueV" % (si8 * 1e3, 8e3 * abs(si8)))
        P("   S_half = d110 - 2 d111 + 2 d112 ... = %+8.2f ueV  -> peak splitting (1/4,1/4,1.5) %6.1f ueV" % (sh8 * 1e3, 8e3 * abs(sh8)))
        P("   d110 + 2 d112 + ... = (S_int + S_half)/2 = %+8.2f ueV ;  d111 + d113 + ... = (S_int - S_half)/4 = %+8.2f ueV" % ((si8 + sh8) / 2e-3, (si8 - sh8) / 4e-3))
        P("   (Sears model assumes d111 = 0, i.e. an L-independent splitting; here S_half/S_int = %.3f)" % (sh8 / si8))
    if any((vn, "P1") in dE for vn in ("O1", "O2")):
        P("\n== orbital dependence (R4, U 4.51): every Fe in an excited minority-orbital class vs the ground-state target (A)")
        for vn in ("A", "O1", "O2"):
            if (vn, "P1") not in dE: continue
            v = variant(os.path.join(HERE, vn)); lab = "target (ground)" if not v.get("ORB") else "class %d (c111_ud +%.1f meV/Fe)" % (v["ORB"], classes(v["U"])[v["ORB"] - 1][0])
            sn = -dE[(vn, "near")] / 16 * 1e3 if (vn, "near") in dE else float("nan"); si = -dE[(vn, "P1")] / 32 * 1e3
            en = "%+.2f" % ((E[(vn, "neel")] - E[("A", "neel")]) / 8) if (vn, "neel") in E and ("A", "neel") in E else "-"
            zz = "%+.4f" % (E[(vn, "ZA")] - E[(vn, "ZB")]) if (vn, "ZA") in E and (vn, "ZB") in E else "-"
            P("   %-4s %-32s S_int(P1) %+8.2f ueV  S_int(near) %+8.2f ueV  near/P1 %s  null ZA-ZB %s  E(neel)-E(neel,A) %s meV/Fe" % (
              vn, lab, si, sn, "%.3f" % (sn / si) if si else "-", zz, en))
    tot = sum(Wt.values()); P("\n== cost: WALL of pw.x outputs per variant (node-h): " + "  ".join("%s %.2f" % (k, w / 3600) for k, w in Wt.items()))
    P("   total %.2f node-h = %.0f core-h (56 cores)" % (tot / 3600, tot / 3600 * 56))
    s = "\n".join(out); print(s); open(os.path.join(HERE, "alt_sum.txt"), "w").write(s + "\n")

if __name__ == "__main__":
    if sys.argv[1] == "run": run(os.path.join(HERE, sys.argv[2]), sys.argv[3:])
    elif sys.argv[1] == "sum": summary()
    elif sys.argv[1] == "uvar": print(VAR[sys.argv[2]]["U"])
    elif sys.argv[1] == "orb":      # pre-check for O1/O2: excited classes of v3_U<U>/orb_target.dat and the sub0/sub1 targets
        for k, (e, w) in enumerate(classes(BASE["U"]), 1):
            t = target(dict(BASE, ORB=k)); print("class %d  E-Emin %8.2f meV/Fe  sub0 %s  sub1 %s" % (k, e, " ".join("%6.3f" % x for x in t[0]), " ".join("%6.3f" % x for x in t[1])))
    elif sys.argv[1] == "bonds":
        for n, nz in [(k, 2 if k in ("I1", "tI1", "H1", "tH1") else 1) for k in ST]: print(n, bonds(n, nz))
