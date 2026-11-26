# Symmetry check of the pilot design: rotated 24-atom cell a1=(1,-1,0), a2=(2,2,0), a3=(0,0,1)
import numpy as np, itertools
a, c, u = 4.6974, 3.3082, 0.3008929724
S = 2.0
# Fe sites: A at integer (n1,n2,n3), B at (n1+.5,n2+.5,n3+.5). Axial F of A along [110], of B along [1-10].
def shell_type(sub, d):
    """classify intra-sublattice bond vector d=(n1,n2,n3) (integers) for sublattice sub (0=A,1=B).
    returns (canonical key, tag) with tag 'D' if bond projects more on the axial-F axis, 'V' otherwise, '0' if unsplit"""
    n1, n2, n3 = d
    par = n1 + n2 if sub == 0 else n1 - n2      # component along own axial axis (x sqrt2/2)
    per = n1 - n2 if sub == 0 else n1 + n2
    key = tuple(sorted((abs(par), abs(per)))) + (abs(n3),)
    if abs(par) == abs(per): return key, '0'
    return key, ('D' if abs(par) > abs(per) else 'V')
def dist(d): return np.sqrt((d[0]*a)**2 + (d[1]*a)**2 + (d[2]*c)**2)

L = np.array([[1,-1,0],[2,2,0],[0,0,1]])        # supercell lattice (rows)
Linv = np.linalg.inv(L)
def red(r):                                      # reduce integer vector mod supercell -> canonical tuple
    f = np.array(r) @ Linv; f = f - np.floor(f + 1e-9); return tuple(np.round(f @ L).astype(int))
cellA = sorted({red((i,j,0)) for i in range(-4,5) for j in range(-4,5)})
print("A sites in cell:", cellA, " -> nFe =", 2*len(cellA))
f4 = {0:1, 1:1, 2:-1, 3:-1}
def pattern(kind):
    """return function sigma(sub, n1,n2,n3) for integer cell index (B site = index + (.5,.5,.5))"""
    if kind == 'P1':  return lambda s,n: f4[(n[0]+n[1]) % 4] if s == 0 else 1
    if kind == 'P1t': return lambda s,n: f4[(n[0]+n[1]) % 4] if s == 1 else 1
    if kind == 'P2':  return lambda s,n: f4[(n[0]+n[1]) % 4] if s == 0 else (-1)**((n[0]+n[1]) % 2)
    if kind == 'P2t': return lambda s,n: f4[(n[0]+n[1]) % 4] if s == 1 else (-1)**((n[0]+n[1]) % 2)
RMAX = 14.5
vecs = [d for d in itertools.product(range(-4,5), range(-4,5), range(-5,6)) if d != (0,0,0) and dist(d) < RMAX]
def intra_sums(sig):
    out = {}
    for s in (0,1):
        for n in cellA:
            for d in vecs:
                key, tag = shell_type(s, d)
                m = (n[0]+d[0], n[1]+d[1], n[2]+d[2])
                out[(key, tag)] = out.get((key, tag), 0) + 0.5 * sig(s, n) * sig(s, m)   # each bond once
    return out
def inter_sum(sig):   # all A-B bonds within RMAX, grouped by distance
    out = {}
    for n in cellA:
        for d in itertools.product(range(-4,4), range(-4,4), range(-5,5)):
            r = np.sqrt(((d[0]+.5)*a)**2 + ((d[1]+.5)*a)**2 + ((d[2]+.5)*c)**2)
            if r < RMAX:
                m = (n[0]+d[0], n[1]+d[1], n[2]+d[2]); k = round(r, 3)
                out[k] = out.get(k, 0) + sig(0, n) * sig(1, m)
    return out
for P in ('P1', 'P2'):
    s1, s2 = intra_sums(pattern(P)), intra_sums(pattern(P + 't'))
    i1, i2 = inter_sum(pattern(P)), inter_sum(pattern(P + 't'))
    print("\n== %s: E(C) - E(tau C) coefficients (x J S^2, per 24-atom cell), intra-sublattice shells:" % P)
    for k in sorted(s1, key=lambda k: (dist((0,0,0)) if 0 else 0, k)):
        d = s1[k] - s2[k]
        if abs(d) > 1e-9:
            key, tag = k
            r = np.sqrt(((key[0]**2 + key[1]**2) / 2.0) * a * a + (key[2] * c)**2)
            print("   shell (par,per,n3)=%s type %s  r=%6.3f A  coeff %+6.1f" % (key, tag, r, d))
    print("   inter-sublattice: max |diff| over all A-B shells = %.1e ; sums in C: %s" % (max(abs(i1[k]-i2[k]) for k in i1), {k: v for k, v in list(i1.items())[:3]}))
