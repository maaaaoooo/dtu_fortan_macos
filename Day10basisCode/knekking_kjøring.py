"""Kjører FE-programmet (ikke-lineær) for en rekke trykklaster på fritt opplagt bjelke med eksentrisk last.
Bruk: legg filen i Day10basisCode og kjør derfra:  python3 kjor_knekking.py
Resultat: knekk_resultater.csv (+ utskrift). Les inn med np.loadtxt(..., delimiter=",", skiprows=1)."""
import subprocess, os, math
import numpy as np

# ---------------- INNSTILLINGER ----------------
KOMPILER = True
KILDER = ["types.f90", "fedata.f90", "link1.f90", "numeth.f90", "plane42rectskewd.f90",
          "processor.f90", "fea.f90", "main.f90"]
L, h, ny = 5.0, 0.25, 8
E, nu, t = 10000.0, 0.3, 0.25
ecc_rader = 1                         # eksentrisitet = ecc_rader*h/ny over senterlinja
P_OVER_PCR = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05]
# ------------------------------------------------

I = t*h**3/12
Pcr = math.pi**2*E*I/L**2
nx = round(L/h*ny); nr = ny + 1
dx, dy = L/nx, h/ny
venstre_mid = (nr + 1)//2
hoyre_mid = nx*nr + (nr + 1)//2
last_node = hoyre_mid + ecc_rader
midt_node = (nx//2)*nr + (nr + 1)//2      # midtspenn, senterlinja

def lag_input(fil, P):
    with open(fil, "w") as f:
        w = f.write
        w(f"/TITLE, BUCKLING {nx}x{ny}\n/PREP7\nET,1,PLANE42\n")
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
        w(f"D,{venstre_mid:6d}, UX, 0.000000000\nD,{venstre_mid:6d}, UY, 0.000000000\n")
        w(f"D,{hoyre_mid:6d}, UY, 0.000000000\n")
        w(f"F,{last_node:6d}, FX, {-P:.10g}\nFINISH\n/SOLU\nANTYPE, STATIC_NL\nFINISH\n")

def les_noder(fil, onsket):
    ut = {}
    with open(fil) as f:
        next(f); next(f)
        for line in f:
            p = line.split()
            if len(p) != 5 or not p[0].isdigit():
                break
            if int(p[0]) in onsket:
                ut[int(p[0])] = (float(p[1]), float(p[2]))
    return ut

if KOMPILER:
    subprocess.run(["gfortran", "-o", "main_program"] + KILDER, check=True)
os.makedirs("matlab_results", exist_ok=True)

rader = []
for r in P_OVER_PCR:
    P = r*Pcr
    navn = f"knekk_r{r:g}".replace(".", "p")
    lag_input(navn, P)
    res = subprocess.run(["./main_program"], input=navn + "\n", text=True, check=True,
                         stdout=subprocess.PIPE)
    konv = "Did not converge" not in res.stdout
    d = les_noder(navn + ".txt", {midt_node, hoyre_mid, last_node})
    v_mid = d[midt_node][1]            # sideutbøyning midtspenn
    u_ende = d[hoyre_mid][0]           # aksial forskyvning i enden (negativ = forkortelse)
    rader.append([r, P, v_mid, v_mid/L, u_ende, u_ende/L, 1.0 if konv else 0.0])
    print(f"P/Pcr={r:g}  P={P:.4f}  v_midt={v_mid:.5f}  u_ende={u_ende:.5f}  " + ("" if konv else "IKKE KONVERGERT"))

R = np.array(rader)
np.savetxt("knekk_resultater.csv", R, delimiter=",", comments="",
           header="P_over_Pcr,P,v_midt,v_midt/L,u_ende,u_ende/L,konvergert")
print(f"Pcr (Euler) = {Pcr:.4f}. Lagret knekk_resultater.csv")