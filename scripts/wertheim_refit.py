# Appendix B: refit of the 57Fe excited-state levels of FeF2 (Wertheim, Phys. Rev. 121, 63 (1961), Table I, 45 K) with
# H = A Iz + B [Iz^2 - 5/4 + (eta_c/6)(I+^2 + I-^2)], z || c (exact 4x4 diagonalization), and the fit-free sign check Tr H^3 = 12 A^2 B.
import numpy as np
from scipy.optimize import least_squares
lev = np.array([-0.389, -0.103, 0.177, 0.315])          # cm/s, zero mean
Iz = np.diag([1.5, 0.5, -0.5, -1.5]); Ip = np.zeros((4, 4))
for k, m in enumerate([0.5, -0.5, -1.5]): Ip[k, k + 1] = np.sqrt(15 / 4 - m * (m + 1))
Im = Ip.T; I = np.eye(4)
H = lambda A, B, eta: A * Iz + B * (Iz @ Iz - 1.25 * I + eta / 6 * (Ip @ Ip + Im @ Im))
E = lambda p: np.sort(np.linalg.eigvalsh(H(*p)))
for A0 in (0.25, -0.25):
    for B0 in (0.04, -0.04):
        for e0 in (1.0, 5.0):
            r = least_squares(lambda p: E(p) - np.sort(lev), [A0, B0, e0])
            print("start A %+.2f B %+.2f eta %.0f -> A %+.4f  B = eQV_cc/4 %+.4f cm/s  eta_c %+.2f  resid %.1e" % (A0, B0, e0, *r.x, np.abs(r.fun).max()))
h = H(0.212, -0.0429, 4.96); print("check Tr H^3 = %.6f, 12 A^2 B = %.6f" % (np.trace(h @ h @ h), 12 * 0.212 ** 2 * -0.0429))
m3 = (lev ** 3).sum(); print("sum of cubed levels %.4f (cm/s)^3 -> B = %.4f cm/s for |A| = 0.212 cm/s" % (m3, m3 / (12 * 0.212 ** 2)))
