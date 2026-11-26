import numpy as np, itertools
exec(open("design_check.py").read().split("for P in")[0])
def pat(Av, Bv):
    return lambda s, n: (Av if s == 0 else Bv)[(n[0] + n[1]) % 4]
cases = {"stripe P1/tP1": (pat((1,1,-1,-1),(1,1,1,1)), pat((1,1,1,1),(1,1,-1,-1))),
         "near nA/nB":   (pat((-1,1,1,1),(-1,-1,-1,-1)), pat((1,1,1,1),(1,-1,-1,-1)))}
for nm, (p1, p2) in cases.items():
    s1, s2 = intra_sums(p1), intra_sums(p2); i1, i2 = inter_sum(p1), inter_sum(p2)
    print("==", nm)
    for k in sorted(s1):
        d = s1[k] - s2[k]
        if abs(d) > 1e-9:
            key, tag = k; r = np.sqrt(((key[0]**2 + key[1]**2) / 2.0) * a * a + (key[2] * c)**2)
            print("   shell (par,per,n3)=%s %s r=%6.3f coeff %+5.1f" % (key, tag, r, d))
    print("   inter max diff", max(abs(i1[k] - i2[k]) for k in i1))
