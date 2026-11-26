# R8 cell a1=(1,-1,0), a2=(2,2,0), a3=(0,0,2): half-integer-L stripe pair, intra-sublattice shells to 14.5 A
import numpy as np, itertools
a, c = 4.6974, 3.3082
L = np.array([[1,-1,0],[2,2,0],[0,0,2]]); Li = np.linalg.inv(L)
def red(r):
    f = np.array(r) @ Li; f = f - np.floor(f + 1e-9); return tuple(np.round(f @ L).astype(int))
cell = sorted({red((i,j,k)) for i in range(-4,5) for j in range(-4,5) for k in range(0,2)})
print("A sites", len(cell))
F4 = {0:1,1:1,2:-1,3:-1}
def key(s, d):
    par = d[0]+d[1] if s == 0 else d[0]-d[1]; per = d[0]-d[1] if s == 0 else d[0]+d[1]
    k = tuple(sorted((abs(par), abs(per)))) + (abs(d[2]),)
    return k, ('0' if abs(par) == abs(per) else ('FF' if abs(par) > abs(per) else 'P'))
vecs = [d for d in itertools.product(range(-4,5), range(-4,5), range(-5,6)) if d != (0,0,0) and np.sqrt((d[0]*a)**2+(d[1]*a)**2+(d[2]*c)**2) < 14.5]
def sums(sig):
    out = {}
    for s in (0,1):
        for n in cell:
            for d in vecs:
                m = (n[0]+d[0], n[1]+d[1], n[2]+d[2]); k = key(s, d)
                out[k] = out.get(k, 0) + 0.5*sig(s,n)*sig(s,m)
    return out
def inter(sig):
    o = {}
    for n in cell:
        for d in itertools.product(range(-4,4), range(-4,4), range(-5,5)):
            r = round(np.sqrt(((d[0]+.5)*a)**2+((d[1]+.5)*a)**2+((d[2]+.5)*c)**2), 3)
            if r < 14.5: m = (n[0]+d[0], n[1]+d[1], n[2]+d[2]); o[r] = o.get(r, 0) + sig(0,n)*sig(1,m)
    return o
pat = {"H1":  lambda s,n: F4[(n[0]+n[1]) % 4]*(-1)**(n[2] % 2) if s == 0 else 1,
       "tH1": lambda s,n: F4[(n[0]+n[1]) % 4]*(-1)**(n[2] % 2) if s == 1 else 1,
       "I1":  lambda s,n: F4[(n[0]+n[1]) % 4] if s == 0 else 1,
       "tI1": lambda s,n: F4[(n[0]+n[1]) % 4] if s == 1 else 1}
for a_, b_ in (("I1","tI1"), ("H1","tH1")):
    s1, s2 = sums(pat[a_]), sums(pat[b_]); i1, i2 = inter(pat[a_]), inter(pat[b_])
    print("==", a_, "-", b_, " (x J S^2, per 48-atom cell); inter max diff", max(abs(i1[k]-i2[k]) for k in i1))
    for k in sorted(s1):
        d = s1[k]-s2[k]
        if abs(d) > 1e-9:
            (p, q, z), t = k; r = np.sqrt((p*p+q*q)/2*a*a + (z*c)**2)
            print("   (par,per,n3)=(%d,%d,%d) %-2s r=%6.3f  coeff %+5.1f" % (p, q, z, t, r, d))
