"""Kjører Fortran-koden for flere laster F og lagrer (F, v) i toppunktet.

Bruk:  python kjor_vonmises.py
Endre EXE, MAL og F_LISTE under ved behov.
"""
import re
import subprocess
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

EXE = Path("./main_program").resolve()          # kompilert Fortran-program
MAL = Path("von_mises_truss")
# F_LISTE = [-0.1, -0.125, -0.15, -0.175, -0.2, -0.225, -0.25, -0.275, -0.3]
F_LISTE = np.linspace(-0.1, -0.3, 20)
KJORMAPPE = Path("vm_runs")                     # inputfiler og output havner her
UT = "vonmises_F_v.csv"

def les_D(fil):
    """Leser nodeforskyvninger fra outputfilen: {node: (u, v)}."""
    D = {}
    with open(fil) as f:
        next(f); next(f)                         # to header-linjer
        for linje in f:
            p = linje.split()
            if len(p) != 5 or not p[0].isdigit():
                break                            # stopper ved "Summation"
            D[int(p[0])] = (float(p[1]), float(p[2]))
    return D

mal = MAL.read_text()
last_re = re.compile(r"^F,\s*(\d+),\s*FY,.*$", re.MULTILINE)
m = last_re.search(mal)
if m is None:
    raise SystemExit("Fant ingen 'F, <node>, FY, ...'-linje i malen.")
node = int(m.group(1))                           # lastnode = målenode
KJORMAPPE.mkdir(exist_ok=True)

resultat = []
for i, F in enumerate(F_LISTE):
    navn = f"vm_{i:02d}"                         # uten filendelse, ellers overskrives inputen av output
    (KJORMAPPE / navn).write_text(last_re.sub(f"F,{node:6d}, FY, {F}", mal))
    r = subprocess.run([str(EXE)], input=navn + "\n", text=True,
                       capture_output=True, cwd=KJORMAPPE)
    ut = KJORMAPPE / f"{navn}.txt"
    if r.returncode != 0 or not ut.exists():
        print(f"F = {F}: kjøringen feilet\n{r.stdout[-500:]}{r.stderr[-500:]}")
        continue
    # u, v = les_D(ut)[node]
    # resultat.append((F, v))
    # print(f"F = {F:8.3f}   v = {v:.6f}")
    u, v = les_D(ut)[node]
    # konv = r.stdout.lower().count("konvergerte")
    konv = r.stdout.lower().count("did not converge")
    resultat.append((F, v, konv))
    print(f"F = {F:8.3f}   v = {v:.6f}   konvergerte: {konv}")

A = np.array(resultat)
# np.savetxt(UT, A, header="F  v_midtpunkt", fmt="%.8e")
np.savetxt(UT, A, header="F  v_midtpunkt  antall_konvergerte", fmt="%.8e")
plt.plot(-A[:, 1], -A[:, 0], "o-")
plt.xlabel("Nedbøyning $-v$"); plt.ylabel("Last $-F$"); plt.grid(True)
plt.savefig("vonmises_F_v.png", dpi=150)
print(f"Lagret {UT} og vonmises_F_v.png")