"""Parameter registry for the MC-RAQR paper (Wang et al., IEEE JSAC 2026, Sec. V-A, V-D).

Every entry: value (SI; angular rates in rad/s), unit, class, source, note.
Classes:  A = in the paper,  B = derived by a formula,  C = other literature / repo,
          D = assumption for this study (reason + sensitivity in PARAMETER_REGISTRY.md).
2pi convention: the paper writes "Omega_p = 10 MHz", "gamma2 = 5.2 MHz" and labels the axes of
Figs. 7-8 "(Hz)".  We read every Rabi frequency / detuning / rate X as X/2pi = value (the usual
convention in the Rydberg literature and in Harnessing); the closed form (10) is homogeneous in
these rates, so rho21 itself does not depend on this choice -- only the derivative d chi/d Omega
(kappa) and the transfer-function frequency axis do.  See OPEN_ISSUES M1.
"""
import numpy as np

TWO_PI = 2 * np.pi
MHz = TWO_PI * 1e6          # angular MHz
REG = {}


def _p(name, value, unit, cls, source, note=""):
    REG[name] = dict(value=value, unit=unit, cls=cls, source=source, note=note)
    return value


# ---- constants (paper prints none of them) ---------------------------------
hbar = _p("hbar", 1.054571817e-34, "J s", "C", "CODATA")
h = _p("h", 6.62607015e-34, "J s", "C", "CODATA")
e = _p("e", 1.602176634e-19, "C", "C", "CODATA", "paper: q = elementary charge")
a0 = _p("a0", 5.29177210903e-11, "m", "C", "CODATA")
eps0 = _p("eps0", 8.8541878128e-12, "F/m", "C", "CODATA")
c = _p("c", 299792458.0, "m/s", "C", "SI")
kB = _p("kB", 1.380649e-23, "J/K", "C", "CODATA")

# ---- atoms / cell (Sec. V-A) -------------------------------------------------
f34 = _p("f34", 6.945e9, "Hz", "A", "Sec. V-A", "47D5/2-48P3/2 (AUX transition)")
mu34 = _p("mu34", 1863.5 * e * a0, "C m", "A", "Sec. V-A",
          "Harnessing uses 1443.459 e a0 for the same pair of states; enters only via Omega_a (given directly)")
f45 = _p("f45", 37.4e9, "Hz", "A", "Sec. V-A", "48P3/2-48S1/2 (MFC + signal transition)")
mu45 = _p("mu45", 1275.23 * e * a0, "C m", "A", "Sec. V-A", "")
L = _p("L", 0.10, "m", "A", "Sec. V-A", "sensor (cell) length 10 cm")
N0 = _p("N0", 4.89e10 * 1e6, "m^-3", "A", "Sec. V-A", "4.89e10 cm^-3")
lambda_p = _p("lambda_p", 852e-9, "m", "C", "Cs D2 line", "|1>=6S1/2 -> |2>=6P3/2 (states given in Sec. V-A, wavelength not)")
lambda_c = _p("lambda_c_laser", 510e-9, "m", "C", "Cs 6P3/2-47D5/2", "not given; not used numerically")
mu12 = _p("mu12", 4.5022 * e * a0, "C m", "C", "repo configureRAQR.m",
          "NOT given in MC-RAQR; repo value (Harnessing prints 2.5 e a0). Enters C -> alpha_p = kp L C")
gamma2 = _p("gamma2", 5.2 * MHz, "rad/s", "A", "Sec. V-A", "decay of |2>; the only decay kept, eq. (9)")
d_beam = _p("d_beam", 1.7e-3, "m", "A", "Sec. V-A", "probe and coupling beam diameter")
P_probe = _p("P_probe", 3.8e-6, "W", "A", "Sec. V-A", "")
P_coupling = _p("P_coupling", 17e-3, "W", "A", "Sec. V-A", "")
Omega_p = _p("Omega_p", 10 * MHz, "rad/s", "A", "Sec. V-A", "'Omega_p = 10 MHz' read as 2pi x 10 MHz; checked vs 3.8 uW in VALIDATION")
Omega_c = _p("Omega_c", 5.04 * MHz, "rad/s", "A", "Sec. V-A", "'Omega_c = 5.04 MHz'")
Delta_p = _p("Delta_p", 0.0, "rad/s", "A", "Sec. II-B", "probe resonant (assumption of eq. 10)")
G_LNA = _p("G_LNA", 10 ** (30 / 10), "-", "A", "Sec. V-A", "30 dB")
phi_0 = _p("phi_0", 0.0, "rad", "A", "Sec. V-A", "input probe phase")
phi_l = _p("phi_l", 0.0, "rad", "A", "Sec. V-A", "local optical phase")
f_c = _p("f_c", 3.4e9, "Hz", "A", "Sec. V-A", "carrier; INCONSISTENT with f45 = 37.4 GHz (OPEN_ISSUES M2)")
N_sub = _p("N_sub", 10, "-", "A", "Sec. V-B/C", "number of subcarriers")

# ---- classical receiver (Sec. V-D) --------------------------------------------
eta0 = _p("eta0", 0.7, "-", "A", "Sec. V-D", "antenna efficiency")
G_ANT = _p("G_ANT", 10 ** (5.5 / 10), "-", "A", "Sec. V-D", "5.5 dB")
G_REC = _p("G_REC", 1.0, "-", "A", "Sec. V-D", "")
F_noise = _p("F_noise", 10 ** (6 / 10), "-", "A", "Sec. V-D", "6 dB")
r_comm = _p("r_comm", 1500.0, "m", "A", "Fig. 9", "")
T = _p("T", 290.0, "K", "D", "assumption", "temperature of ITN not given")

# ---- sensing scenarios (Figs. 10, 11) -------------------------------------------
targets_fig10 = _p("targets_fig10", [(16.1, 300.1), (19.4, 330.2), (23.5, 370.3), (26.9, 400.4)], "(deg, m)", "A", "Fig. 10")
targets_fig11 = _p("targets_fig11", [(16.1, 580.1), (19.4, 630.2), (23.5, 660.3), (26.9, 710.4)], "(deg, m)", "A", "Fig. 11")
M_fig11 = _p("M_fig11", 40, "-", "A", "Fig. 11")

# ---- class D: everything the paper does not state -----------------------------
Delta_c = _p("Delta_c", 0.0, "rad/s", "D", "assumption",
             "coupling detuning not given; 0 = standard EIT condition. Sensitivity in VALIDATION")
Delta_x = _p("Delta_x", 0.0, "rad/s", "D", "assumption",
             "MFC/signal detuning from f45 not given; 0 (f_c = 3.4 GHz would give |Delta_x| = 2pi x 34 GHz)")
Delta_s_is_Delta_x = _p("Delta_s", "Delta_x", "-", "D", "assumption", "Delta_s in eq. (53) is undefined; read as Delta_x (tested)")
B_uniform = _p("B_uniform", 20, "-", "D", "Fig. 7 (B-panel)", "comb lines; Fig.7 kappa(B)=4e9/sqrt(B) gives B~20 (uniform) and ~12 (non-uniform)")
B_nonuniform = _p("B_nonuniform", 12, "-", "D", "Fig. 7 (B-panel)", "see B_uniform")
d_array_over_lambda = _p("d_array/lambda_c", 0.5, "-", "D", "assumption", "ULA spacing d not given; half wavelength")
J_snap = _p("J_snap", 10, "-", "D", "assumption", "snapshots per subcarrier; Fig. 6 uses 10 symbols")

# ---- ARC 3.10.2 reference values (class C; recomputed live and checked by run_figs `arc`) --------------
# The printed mu34 = 1863.5 and mu45 = 1275.23 e a0 are the sigma-polarised STRETCHED-state dipoles
# (47D5/2 m=5/2 -> 48P3/2 m=3/2 -> 48S1/2 m=1/2).  The same chain fixes the probe/coupling dipoles below.
E_A0_CODATA = 1.602176634e-19 * 5.29177210903e-11
arc_mu12 = _p("arc_mu12", 3.16685 * E_A0_CODATA, "C m", "C", "ARC 3.10.2",
              "6S1/2 m1/2 -> 6P3/2 m3/2 (sigma+), stretched chain consistent with mu34, mu45 of the paper")
arc_mu23 = _p("arc_mu23", 0.0241207 * E_A0_CODATA, "C m", "C", "ARC 3.10.2", "6P3/2 m3/2 -> 47D5/2 m5/2 (sigma+)")
arc_f34 = _p("arc_f34", 6.94517001e9, "Hz", "C", "ARC 3.10.2", "47D5/2 -> 48P3/2")
arc_f45 = _p("arc_f45", 37.3665177e9, "Hz", "C", "ARC 3.10.2", "48P3/2 -> 48S1/2 (paper 37.4 GHz)")
arc_gamma2 = _p("arc_gamma2", 2 * np.pi * 5.222663e6, "rad/s", "C", "ARC 3.10.2", "6P3/2, 1/tau")
arc_gamma_ryd = _p("arc_gamma_ryd", tuple(2 * np.pi * np.array([3973.96, 1742.03, 2997.42])), "rad/s", "C", "ARC 3.10.2",
                   "1/tau of 47D5/2, 48P3/2, 48S1/2 at T = 290 K (spont. + BBR); OMITTED by eq. (9)")
