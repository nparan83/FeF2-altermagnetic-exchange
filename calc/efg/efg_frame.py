# efg_frame.py - full 57Fe EFG frame per orbital class (Fe1 = corner Fe; Fe2 is its C4z image) from gipaw g<m>.out:
# principal values |Vxx|<=|Vyy|<=|Vzz| (Ha/bohr^2), their directions, and V_cc = c.V.c. With the AFM moments along c, the
# first-order quadrupole shift of the magnetic sextet is 2eps = eQ V_cc / 2 (frame-free; no eta/phi convention needed).
import re, glob, os, numpy as np
MHZ = 37.594 * 1.0    # eQV/h per Ha/bohr^2 for Q(57Fe*) = 0.16 b ; 1 mm/s = 11.6248 MHz
print("U     m  Vxx     Vyy     Vzz     eta    Vzz-axis            c along  V_cc     2eps(MHz) 2eps(mm/s)  dE_Q(mm/s)")
for d in sorted(glob.glob("U*")):
    for f in sorted(glob.glob(d + "/g*.out"), key=lambda x: int(re.search(r"g(\d+)\.out", x).group(1))):
        t = open(f).read()
        if "total EFG (symmetrized)" not in t: continue
        b = t.split("total EFG (symmetrized)")[1]
        V = np.array([[float(x) for x in l.split()[2:5]] for l in b.splitlines()[:40] if re.match(r"\s+Fe\S*\s+1\s+-?\d", l)][:3])
        w, v = np.linalg.eigh(V); o = np.argsort(np.abs(w)); w, v = w[o], v[:, o]
        eta = (w[0] - w[1]) / w[2]; vcc = V[2, 2]; cax = "xyz"[int(np.argmax(np.abs(v[2, :])))]
        two_eps = MHZ * vcc / 2; dq = MHZ * w[2] / 2 * np.sqrt(1 + eta ** 2 / 3)
        print("%-5s %-2s %+7.4f %+7.4f %+7.4f %5.3f  (%6.3f %6.3f %6.3f)   %s     %+7.4f  %+8.2f  %+8.3f    %+8.3f" % (d[1:],
              re.search(r"g(\d+)\.out", f).group(1), w[0], w[1], w[2], eta, *v[:, 2], cax, vcc, two_eps, two_eps / 11.6248, dq / 11.6248))
