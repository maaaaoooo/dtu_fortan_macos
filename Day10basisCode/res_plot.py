import numpy as np
import matplotlib.pyplot as plt
from scipy.special import ellipk, ellipkinc, ellipe, ellipeinc

res = ['fiskestang', 'knekking', 'von_mises_link', 'von_mises_cont', 'link_test', 'Buckling']
a = res[-1]
E = 1e4
I = (0.25**4)/12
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

    L_Delta_L = 1 - (np.sqrt(2)/alpha) * ((np.sin(phi0))**(1/2))

    E = 10000
    h = 0.25
    b = 0.25
    I = (1/12)*(h**3)*(b)
    L = 5

    # R = np.loadtxt("resultater.csv", delimiter=",", skiprows=1)
    # alpha2        = R[:,0]
    # P             = R[:,1]
    # fe_delta_L    = R[:,2]   # FE  δ/L
    # fe_Lminus_L   = (R[:,3]-1)*(-1) # FE  (L-Δ)/L
    # ela_delta_L   = R[:,4]   # elastica  δ/L
    # ela_Lminus_L  = (R[:,5]-1)*(-1)   # elastica  (L-Δ)/L

    R = np.loadtxt("deformations.dat")
    P =       R[:, 0]*(-1)
    Delta_x = R[:, 1]*(-1)
    Delta_y = R[:, 2]*(-1)
    konv =    R[:, 3]

    alpha2 = (P * (L**2)) / (E * I)
    fe_delta_x = Delta_x / L
    fe_delta_y = Delta_y / L

    plot_lin = (alpha**2)/3

    plt.plot(alpha**2, delta_L, label=r"Analytic: $\delta_y/L$", linestyle = '--')
    plt.plot(alpha**2, L_Delta_L, label=r"Analytic: $\delta_x/L$", linestyle = '--')
    # plt.plot(alpha2, fe_delta_L,  'o', label=r'FE: $δ_y/L$')
    # plt.plot(alpha2, fe_Lminus_L, 's', label=r'FE: $δ_x/L$')
    # plt.plot(alpha2, fe_delta_x, color = 'green', alpha = 0.6)
    # plt.plot(alpha2, fe_delta_y, color = 'green', alpha = 0.6)
    for i in range(len(konv)):
        if konv[i] == 1:
            plt.plot(alpha2[i], fe_delta_x[i], 'o', color = 'green', alpha = 0.6)
            plt.plot(alpha2[i], fe_delta_y[i], 'o', color = 'green', alpha = 0.6)
        else:
            plt.plot(alpha2[i], fe_delta_x[i], 'o', color = 'red', alpha = 0.6)
            plt.plot(alpha2[i], fe_delta_y[i], 'o', color = 'red', alpha = 0.6)

    plt.plot(alpha**2, plot_lin, label = 'Analytic: Linear', color = 'k', linestyle = '--')
    plt.scatter([],[], label = 'FE converged', color = 'green')
    plt.scatter([],[], label = 'FE dit not converge', color = 'red')
    plt.xlabel(r"$\alpha^2 = PL^2/B$", fontsize = 12)
    plt.ylabel(r'$\delta/L$', fontsize = 12)
    plt.grid()
    plt.ylim(0, 1)
    plt.xlim(0, 6.3)
    plt.legend(fontsize = 12, loc = 'upper left')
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

if (a == 'von_mises_link'):
    R = np.loadtxt("deformations.dat")
    F =     R[:,0]*(-1)
    def_m = R[:,2]*(-1)
    konv = R[:, 3]
    A = 0.05
    h = 0.4
    L = 1.5
    L0 = np.sqrt((L**2)+(h**2))

    idx = 0
    for i in range(2, len(def_m)-1):
        std = def_m[1]-def_m[0]
        if (def_m[i+1]-def_m[i]) > 10*std:
            idx = i
            break

    def_analytic = np.linspace(0, 1, 100)
    P_analytic = 2 * E * A * ((h/L0)**3) * ((def_analytic/h) - (3/2)*((def_analytic/h)**2) + (1/2)*((def_analytic/h)**3))

    # plt.plot(def_m, F, marker = 'o')
    plt.plot(def_m, F, "-", color="blue", label = 'FE Displacement', alpha = 0.6, marker = 'o')
    plt.plot(def_analytic, P_analytic, "-", color="black", label = 'Analytical Displacement')
    plt.axhline(F[idx], 0, 1, color = 'black', linestyle = '--', label = (r'$P_{cr}$' f'= {F[idx]:.3f}' r', Snap-through'))
    # plt.scatter(def_m, F, c=farger, zorder=3, label = 'NR converged')
    # plt.scatter([], [], c="red", label="NR did not converge")
    # plt.xlim(0, 0.5)
    # plt.ylim(-0.3, 0.5)
    plt.xlabel(r'Deformation at midpoint', fontsize = 12)
    plt.ylabel(r'Force', fontsize = 12)
    plt.grid()
    plt.legend(fontsize = 12)
    plt.tight_layout()
    plt.show()

if (a == 'von_mises_cont'):
    R = np.loadtxt("deformations.dat")
    F =     R[:,0]*(-1)
    def_m = R[:,2]*(-1)
    konv = R[:, 3]
    h = 0.2
    b = 0.25
    L = 2
    L0 = np.sqrt((L**2)+(h**2))
    A = h * b

    idx = 0
    for i in range(2, len(def_m)-1):
        std = def_m[1]-def_m[0]
        if (def_m[i+1]-def_m[i]) > 10*std:
            idx = i
            break

    def_analytic = np.linspace(0, 1, 100)
    P_analytic = 2 * E * A * ((h/L0)**3) * ((def_analytic/h) - (3/2)*((def_analytic/h)**2) + (1/2)*((def_analytic/h)**3))

    # plt.plot(def_m, F, marker = 'o')
    plt.plot(def_m, F, "-", color="blue", label = 'Displacement trend')
    plt.plot(def_analytic, P_analytic, "--", color="black", label = 'Analytical force')
    plt.axhline(F[idx], 0, 1, color = 'red', label = r'$P_{cr}$: Snap-through')
    # plt.scatter(def_m, F, c=farger, zorder=3, label = 'NR converged')
    # plt.scatter([], [], c="red", label="NR did not converge")
    plt.xlim(0, 0.6)
    plt.ylim(-0.3, 2)
    plt.xlabel(r'Deformation at midpoint', fontsize = 12)
    plt.ylabel(r'Force', fontsize = 12)
    plt.grid()
    plt.legend(fontsize = 12)
    plt.tight_layout()
    plt.show()

if a == 'link_test':
    R = np.loadtxt("deformations.dat")
    P = (R[:,0]*2*3)
    Delta_x = R[:,1]
    plt.plot(Delta_x, P)
    plt.xlabel(r'Deformation $\delta_x$')
    plt.ylabel(r'Force [kN]')
    plt.grid()
    plt.show()

if a == 'Buckling':
    # R_120 = np.loadtxt('Buckling120x2.dat')
    R_120 = np.loadtxt('Buckling.dat')
    F1_120 = R_120[:, 0]*(-1)
    F2_120 = R_120[:, 1]*(-1)
    D1_120 = R_120[:, 2]
    D2_120 = R_120[:, 3]
    R_240 = np.loadtxt('Buckling240x4.dat')
    F1_240 = R_120[:, 0]*(-1)
    F2_240 = R_120[:, 1]*(-1)
    D1_240 = R_120[:, 2]
    D2_240 = R_120[:, 3]
    R_600 = np.loadtxt('Buckling600x6.dat')
    F1_600 = R_120[:, 0]*(-1)
    F2_600 = R_120[:, 1]*(-1)
    D1_600 = R_120[:, 2]
    D2_600 = R_120[:, 3]
    R_1200 = np.loadtxt('Buckling1200x8.dat')
    F1_1200 = R_120[:, 0]*(-1)
    F2_1200 = R_120[:, 1]*(-1)
    D1_1200 = R_120[:, 2]
    D2_1200 = R_120[:, 3]
    R = [R_120, R_240, R_600, R_1200]

    L = 6000
    E = 210000
    b = 70
    thk = 112
    I = (1/12) * (b**3) * thk

    P_cr = ((np.pi**2) * E * I) / ((L*0.7)**2)

    for i in range(len(D1_120)-1):
        if (D1_120[i] * D1_120[i+1]) < (-1):
            idx_unst = i
            break
        else:
            idx_unst = -1

    for i in range(1, len(D1_120)-1):
        if (D1_120[i+1]-D1_120[i]) > 2 * (D1_120[i]-D1_120[i-1]):
            idx_pcr = i
            break
        else:
            idx_pcr = -1

    # c0 = D1_120[1] / F1_120[1]                       # initial "mykhet" (mm/kN)
    # for i in range(1, len(D1_120) - 1):
    #     c = (D1_120[i+1] - D1_120[i]) / (F1_120[i+1] - F1_120[i])
    #     if c > 50 * c0:                          # 20 = valgt terskel
    #         idx_pcr = i
    #         break
    #     else:
    #         idx_pcr = None                           # ingen treff, ikke bruk -1

    L_knekk = L/100
    for i in range(len(D1_120)):
        if D1_120[i]>L_knekk:
            idx_pcr = i
            break
        else:
            idx_pcr = -1

    for i in range(len(D2_120)):
            if D2_120[i]>L_knekk:
                idx_pcr_2 = i
                break
            else:
                idx_pcr_2 = -1
    trrr = np.zeros_like(D2_120)
    # Deformation
    # 120x2:
    plt.plot(F1_120*1e-3, D1_120, marker = 'x', label = 'Left rail', alpha = 0.7)
    plt.title('t240x16_ecc_3')
    plt.plot(F1_120*1e-3, D2_120, marker = 'v', label = 'Right rail', alpha = 0.7)
    plt.axvline(P_cr*1e-3 ,linestyle ='--', color = 'red' ,label = (r'$P_{cr, Euler}$'f' = {P_cr*1e-3:.3f} [kN]'))
    plt.axvline(F1_120[idx_pcr]*1e-3, color = 'green', linestyle = '--',label = (r'$P_{cr, FE}$' f'    = {F1_120[idx_pcr]*1e-3:.3f} [kN]'))
    # plt.axvline(F1_120[idx_pcr_2]*1e-3, color = 'green', linestyle = '--',label = (r'$P_{cr, FE, Right-Rail}$' f'    = {F1_120[idx_pcr_2]*1e-3:.3f} [kN]'))
    # 240x4
    # ax[0].plot(F1_240*1e-3, D1_240, marker = 'v', label = 't240x4')
    # ax[1].plot(F2_240, D2_240, marker = 'o')
    # 600x6
    # ax[0].plot(F1_600*1e-3, D1_600, marker = '^', label = 't600x4')
    # ax[2].plot(F2_600, D2_600, marker = 'o')
    # 1200x8
    # ax[0].plot(F1_1200*1e-3, D1_1200, marker = 'x', label = 't1200x8')
    # ax[3].plot(F2_1200, D2_1200, marker = 'o')
    # Show
    # plt.xlim(600000, 700000)
    # plt.ylim(500, 600)
    plt.ylabel(r'Deformation at midpoint [mm]', fontsize = 12)
    plt.xlabel(r'Force [kN]', fontsize = 12)
    plt.grid()
    plt.legend(fontsize = 12, loc = 'upper right')
    plt.xlim(0, 450)
    plt.ylim(-200, 600)

    # Difference:

    # ax[1].plot(F1_120*1e-3, np.abs(D1_120 - D2_120), label = '|left - right|', marker = 'x')
    # # ax[1].plot(F1_120, np.abs(D1_120 - D1_600), label = '|t120-t600|', marker = '^')
    # # ax[1].plot(F1_120, np.abs(D1_120 - D1_1200), label = '|t120-t1200|', marker = '<')
    # ax[1].set_ylabel(r'Deviation at midpoint [mm]', fontsize = 12)
    # ax[1].set_xlabel(r'Force [kN]', fontsize = 12)
    # ax[1].grid()
    # ax[1].legend(fontsize = 12)
    plt.show()