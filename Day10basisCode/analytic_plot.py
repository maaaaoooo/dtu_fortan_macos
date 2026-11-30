"""Bruk:  python sammenlign.py P fil1.out [fil2.out ...] [--save]   (filnavn brukes som label)
Sammenligner FE-deformasjon (senterlinje) med analytisk elastica for utkrager med endelast P.
Forutsetter geometri: L=5, h=1, t=0.25, E=1e4, mesh (5n)x(n) med nodene nummerert kolonnevis."""
import sys
import numpy as np
import matplotlib
if "--save" in sys.argv:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_bvp

L, h, t, E = 5.0, 0.25, 0.25, 1.0e4
I = t * h**3 / 12

def les_D(fil):
    rows = []
    with open(fil) as f:
        next(f); next(f)
        for line in f:
            p = line.split()
            if len(p) != 5 or not p[0].isdigit():
                break
            rows.append([float(p[1]), float(p[2])])
    return np.array(rows)

def elastica(P, EI, L, n=200):
    def f(s, z):
        return np.vstack([z[1], (P/EI)*np.cos(z[0]), np.cos(z[0]), np.sin(z[0])])
    def bc(za, zb):
        return np.array([za[0], za[2], za[3], zb[1]])
    s = np.linspace(0, L, n)
    z0 = np.zeros((4, n)); z0[2] = s
    z = solve_bvp(f, bc, s, z0, tol=1e-10).sol(s)
    return z[2], z[3]

args = [a for a in sys.argv[1:] if not a.startswith("--")]
P, filer = float(args[0]), args[1:]
N = len(les_D(filer[0]))
ney = next(n for n in range(1, 1000) if (int(L/h)*n + 1)*(n + 1) == N)   # elementer i høyden (L/h=5 elementer per ney)
ncol, nrow = int(L/h)*ney + 1, ney + 1
print(f"Mesh: {ncol-1} x {ney}")
x = np.repeat(np.linspace(0, L, ncol), nrow)
y = np.tile(np.linspace(0, h, nrow), ncol)
mid = np.abs(y - h/2) < 1e-9
xc, yc = x[mid], y[mid]
xa, ya = elastica(P, E*I, L)

plt.figure()
plt.plot(xc, yc, 'k--', label='Udeformert')
for fil in filer:
    U = les_D(fil)
    uc, vc = U[mid, 0], U[mid, 1]
    print(f"{fil}: tupp u = {uc[-1]:.4f}, v = {vc[-1]:.4f}")
    plt.plot(xc+uc, yc+vc, 'o-', label=fil)
print(f"Analytisk: tupp u = {xa[-1]-L:.4f}, v = {ya[-1]:.4f}")
plt.plot(xa, h/2+ya, 'r-', label='Analytisk (elastica)')
plt.axis('equal'); plt.grid(True); plt.legend()
if "--save" in sys.argv:
    plt.savefig("sammenligning.png", dpi=150)
else:
    plt.show()