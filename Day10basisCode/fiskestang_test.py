"""Kjører FE-programmet for en rekke laster og lagrer delta/L og (L-Delta)/L.
Bruk: legg filen i Day10basisCode, og kjør derfra:  python3 kjor_laster.py
Resultat: resultater.csv og resultater.png"""
import subprocess, os
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_bvp

# ---------------- INNSTILLINGER (juster disse) ----------------
KILDER = ["types.f90", "fedata.f90", "link1.f90", "numeth.f90", "plane42rectskewd.f90",
          "processor.f90", "fea.f90", "main.f90"]
OUTPUT = lambda navn: navn + ".txt"   # programmet skriver <inputnavn>.txt
L, h, ny = 5.0, 0.25, 8           # lengde, høyde, elementer over høyden
E, nu, t = 10000.0, 0.3, 0.25
# ALPHA2 = [0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 20]   # alpha^2 = P L^2/(E I)
ALPHA2 = [30, 40, 50]   # alpha^2 = P L^2/(E I)

# --------------------------------------------------------------

I = t * h**3 / 12
nx = round(L/h*ny); nr = ny + 1
dx, dy = L/nx, h/ny
tupp = nx*nr + (nr + 1)//2        # midtnode i enden

def lag_input(fil, P):
    with open(fil, "w") as f:
        w = f.write
        w(f"/TITLE, CANTILEVER {nx}x{ny}\n/PREP7\nET,1,PLANE42\n")
        w(f"MP,EX,1,  {E:.8f}\nMP,PRXY,1, {nu:.8f}\nMP,DENS,1,  1.00000000\nR,1, {t:.8f}\n")
        n = 0
        for i in range(nx+1):
            for j in range(nr):
                n += 1
                w(f"N,{n:6d}, {i*dx:.8f}, {j*dy:.8f}, 0.\n")
        e = 0
        for i in range(nx):
            for j in range(ny):
                e += 1
                n1 = i*nr + j + 1
                w(f"EN,{e:6d},{n1:6d},{n1+nr:6d},{n1+nr+1:6d},{n1+1:6d}\n")
        for k in range(1, nr+1):
            w(f"D,{k:6d}, UX, 0.000000000\nD,{k:6d}, UY, 0.000000000\n")
        w(f"F,{tupp:6d}, FY, {-P:.10g}\nFINISH\n/SOLU\nANTYPE, STATIC_NL\nFINISH\n")

def les_tupp(fil):
    with open(fil) as f:
        next(f); next(f)
        for line in f:
            p = line.split()
            if len(p) == 5 and p[0].isdigit() and int(p[0]) == tupp:
                return float(p[1]), float(p[2])
    raise RuntimeError(f"fant ikke node {tupp} i {fil}")

def elastica(P, EI, L, n=400):
    def f(s, z):
        return np.vstack([z[1], (P/EI)*np.cos(z[0]), np.cos(z[0]), np.sin(z[0])])
    def bc(za, zb):
        return np.array([za[0], za[2], za[3], zb[1]])
    s = np.linspace(0, L, n)
    z0 = np.zeros((4, n)); z0[2] = s
    z = solve_bvp(f, bc, s, z0, tol=1e-10).sol(s)
    return z[2][-1], z[3][-1]

subprocess.run(["gfortran", "-o", "main_program"] + KILDER, check=True)
os.makedirs("matlab_results", exist_ok=True)
rader = []
for a2 in ALPHA2:
    P = a2*E*I/L**2
    navn = f"last_a2_{a2:g}".replace(".", "p")
    lag_input(navn, P)
    subprocess.run(["./main_program"], input=navn + "\n", text=True, check=True, stdout=subprocess.DEVNULL)
    u, v = les_tupp(OUTPUT(navn))
    xa, ya = elastica(P, E*I, L)
    rader.append([a2, P, -v/L, (L+u)/L, -ya/L, xa/L])
    print(f"alpha^2={a2:g}  P={P:.4f}  FE: d/L={-v/L:.4f} (L-D)/L={(L+u)/L:.4f}   elastica: {-ya/L:.4f} {xa/L:.4f}")

R = np.array(rader)
np.savetxt("resultater.csv", R, delimiter=",", comments="",
           header="alpha2,P,FE_delta/L,FE_(L-Delta)/L,elastica_delta/L,elastica_(L-Delta)/L")

plt.figure()
plt.plot(R[:,2], R[:,0], 'o', label='FE  δ/L')
plt.plot(R[:,3], R[:,0], 's', label='FE  (L-Δ)/L')
plt.plot(R[:,4], R[:,0], '-', label='Elastica  δ/L')
plt.plot(R[:,5], R[:,0], '--', label='Elastica  (L-Δ)/L')
plt.ylabel(r'$\alpha^2 = PL^2/EI$'); plt.grid(True); plt.legend()
plt.savefig("resultater.png", dpi=150)