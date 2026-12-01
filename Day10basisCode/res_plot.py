import numpy as np
import matplotlib.pyplot as plt
from scipy.special import ellipk, ellipkinc, ellipe, ellipeinc

res = ['fiskestang', 'knekking', 'von_mises']
a = res[2]
E = 10e4
I = (0.25**2)/12
L = 5

if (a == 'fiskestang'):
    
    phi0 = np.linspace(1e-3, np.radians(89.9), 200)
    k = np.sqrt((1 + np.sin(phi0))/2)

    theta1 = np.arcsin(1/(np.sqrt(2)*k))
    m = k**2

    F_k = ellipk(m)
    F_k_theta1 = ellipkinc(theta1, m)
    E_k = ellipe(m)
    E_k_theta1 = ellipeinc(theta1, m)

    alpha = F_k - F_k_theta1
    E_diff = E_k - E_k_theta1

    delta_L = 1 - (2/alpha) * (E_diff)

    L_Delta_L = ((np.sqrt(2)/alpha) * ((np.asin(2*(k**2) - 1))**(1/2)) - 1)*(-1)

    R = np.loadtxt("resultater.csv", delimiter=",", skiprows=1)
    alpha2        = R[:,0]
    P             = R[:,1]
    fe_delta_L    = R[:,2]   # FE  δ/L
    fe_Lminus_L   = (R[:,3]-1)*(-1) # FE  (L-Δ)/L
    ela_delta_L   = R[:,4]   # elastica  δ/L
    ela_Lminus_L  = (R[:,5]-1)*(-1)   # elastica  (L-Δ)/L

    plot_lin = (alpha**2)/3

    plt.plot(alpha**2, delta_L, label=r"Analytic: $\delta_y/L$", linestyle = '--')
    plt.plot(alpha**2, L_Delta_L, label=r"Analytic: $\delta_x/L$", linestyle = '--')
    plt.plot(alpha2, fe_delta_L,  'o', label=r'FE: $δ_y/L$')
    plt.plot(alpha2, fe_Lminus_L, 's', label=r'FE: $δ_x/L$')
    plt.plot(alpha**2, plot_lin, label = 'Linear', color = 'k', linestyle = '--')
    plt.xlabel(r"$\alpha^2 = PL^2/B$", fontsize = 12)
    plt.ylabel(r'$\delta/L$', fontsize = 12)
    plt.grid()
    plt.ylim(0, 1)
    plt.xlim(0, 10.5)
    plt.legend(fontsize = 12)
    plt.tight_layout()
    plt.show()

if (a == 'knekking'):
    R = np.loadtxt("knekk_resultater.csv", delimiter=",", skiprows=1)
    P_pcr        = R[:,0]
    P             =R[: 1]
    v_mid        = R[:,2]
    v_mid_L      = R[:,3]
    u_end        = R[:,4]
    u_end_L      = R[:,5]
    konvergert   = R[:,6]

    konv = []
    not_k = []
    for i in range(len(konvergert)):
        if konvergert[i] == 1:
            konv.append(i)
        else:
            not_k.append(i)

    plt.scatter(P_pcr[konv], v_mid[konv], color = 'green', label = 'NR converged')
    plt.scatter(P_pcr[not_k], v_mid[not_k], color = 'red', label = 'NR did not converge')
    plt.plot(P_pcr, v_mid, label = r'Deformation at $x=\frac{L}{2}$', color = 'black')
    plt.xlabel(r'$P/P_{cr}$', fontsize = 12)
    plt.ylabel(r'Deformation at midspan $x = \frac{L}{2}$', fontsize = 12)
    plt.axvline(1, -3, 2, label = r'$P_{cr}$', linestyle = '--')
    plt.grid()
    plt.ylim(-1.2, 0.2)
    plt.xlim(0.2, 1.2)
    plt.legend(fontsize = 12)
    plt.tight_layout()
    plt.show()

if (a == 'von_mises'):
    R = np.loadtxt("vonmises_F_v.csv")
    F =     R[:,0]*(-1)
    def_m = R[:,1]*(-1)
    konv =  R[:,2]

    idx = 0
    for i in range(2, len(def_m)-1):
        std = def_m[1]-def_m[0]
        if (def_m[i+1]-def_m[i]) > 10*std:
            idx = i
            break
    print(i)
    print(def_m[idx])

    farger = ["green" if k == 0 else "red" for k in konv]

    # plt.plot(def_m, F, marker = 'o')
    plt.plot(def_m, F, "-", color="gray", label = 'Displacement trend')
    plt.axhline(F[idx], 0, 1, color = 'black', linestyle = '--', label = r'$P_{cr}$: Snap-through')
    plt.scatter(def_m, F, c=farger, zorder=3, label = 'Green = Converged')
    plt.scatter([], [], c="red", label="Red = Not converged")
    plt.xlim(0, 0.32)
    plt.xlabel(r'Deformation at midpoint', fontsize = 12)
    plt.ylabel(r'Force', fontsize = 12)
    plt.grid()
    plt.legend(fontsize = 12)
    plt.tight_layout()
    plt.show()