"""Parameter registry for the Harnessing paper (Sec. IV-B, V-A).

Every entry: value (SI, angular rates in rad/s), unit, class, source, note.
Classes:  A = in the paper,  B = derived by a formula,  C = other literature / repo,
          D = assumption for this study (see PARAMETER_REGISTRY.md, sensitivity given there).
"""
import numpy as np

TWO_PI = 2 * np.pi
REG = {}


def _p(name, value, unit, cls, source, note=""):
    REG[name] = dict(value=value, unit=unit, cls=cls, source=source, note=note)
    return value


# ---- constants -------------------------------------------------------------
e = _p("e", 1.6e-19, "C", "A", "Sec. IV-B", "value printed in the paper")
a0 = _p("a0", 5.2e-11, "m", "A", "Sec. IV-B", "paper prints 5.2e-11 (CODATA 5.29e-11)")
hbar = _p("hbar", 1.054571817e-34, "J s", "C", "CODATA", "not given in the paper")
h = _p("h", 6.62607015e-34, "J s", "C", "CODATA", "")
kB = _p("kB", 1.380649e-23, "J/K", "C", "CODATA", "")
eps0 = _p("eps0", 8.854e-12, "F/m", "A", "Sec. IV-B", "")
Z0 = _p("Z0", 377.0, "Ohm", "A", "Sec. IV-B", "")
c = _p("c", 299792458.0, "m/s", "C", "SI", "")

# ---- atoms / cell ----------------------------------------------------------
L = _p("L", 1e-2, "m", "A", "Sec. IV-B", "vapor-cell length")
N0 = _p("N0", 4.89e10 * 1e6, "m^-3", "A", "Sec. IV-B", "4.89e10 cm^-3")
gamma2 = _p("gamma2", TWO_PI * 5.2e6, "rad/s", "A", "Sec. IV-B", "gamma2/2pi = 5.2 MHz")
gamma3 = _p("gamma3", TWO_PI * 3.9e3, "rad/s", "A", "Sec. IV-B", "47D5/2 inverse lifetime /2pi = 3.9 kHz")
gamma4 = _p("gamma4", TWO_PI * 1.7e3, "rad/s", "A", "Sec. IV-B", "48P3/2 inverse lifetime /2pi = 1.7 kHz")
mu_RF = _p("mu_RF", 1443.459 * e * a0, "C m", "A", "Sec. IV-B", "|3>-|4> dipole (sign irrelevant)")
mu12 = _p("mu12", 2.5 * e * a0, "C m", "A", "Sec. IV-B",
          "paper: 'p12 = (2.5 e a0)^2' -> interpreted as mu12 = 2.5 e a0 (p12 denotes mu^2 in eq. 3). "
          "Repo uses 4.5022 e a0. Enters alpha = kp L C0 Abar; see OPEN_ISSUES")
f_RF = _p("f_RF", 6.9e9, "Hz", "A", "Sec. IV-B", "")

# ---- lasers ----------------------------------------------------------------
lambda_p = _p("lambda_p", 852e-9, "m", "A", "Sec. IV-B", "")
lambda_c = _p("lambda_c", 510e-9, "m", "A", "Sec. IV-B", "")
P_in = _p("P_in", 20.7e-6, "W", "A", "Sec. IV-B", "probe power")
d_probe = _p("d_probe", 0.76e-3, "m", "A", "Sec. IV-B", "1/e^2 probe diameter")
Omega_p = _p("Omega_p", TWO_PI * 8e6, "rad/s", "A", "Sec. IV-B", "Omega_p/2pi = 8 MHz")
Omega_c = _p("Omega_c", TWO_PI * 1e6, "rad/s", "A", "Sec. IV-B", "Omega_c/2pi = 1 MHz")

# ---- operating points ------------------------------------------------------
Omega_RF_lofree = _p("Omega_RF_lofree", TWO_PI * 6e6, "rad/s", "A", "Sec. IV-B", "LO-free example")
Omega_RF_lod = _p("Omega_RF_lod", TWO_PI * 20e3, "rad/s", "A", "Sec. IV-B", "LO-dressed example")
Omega_LO = _p("Omega_LO", TWO_PI * 4.23e6, "rad/s", "A", "Sec. IV-B", "= Gamma/sqrt(3), checked in VALIDATION")
B = _p("B", 100e3, "Hz", "A", "Sec. IV-B", "bandwidth of the atomic system")
delta_f = _p("delta_f", 15e3, "Hz", "A", "Sec. IV-B", "LO-RF beat frequency")

# ---- detection chain ---------------------------------------------------------
G_LNA = _p("G_LNA", 10 ** (20 / 10), "-", "A", "Sec. IV-B", "20 dB")
R_L = _p("R_L", 50.0, "Ohm", "A", "Sec. IV-B", "")
D_resp = _p("D", 0.55, "A/W", "A", "Sec. IV-B", "PD responsivity")
T = _p("T", 290.0, "K", "A", "Sec. IV-B", "")
eta_eff = _p("eta_eff", 0.5, "-", "A", "Sec. IV-B", "PD quantum efficiency")

# ---- link --------------------------------------------------------------------
P_Tx = _p("P_Tx", 1.0, "W", "A", "Sec. V-A", "30 dBm")
G_Tx = _p("G_Tx", 10 ** (2.15 / 10), "-", "A", "Sec. V-A", "2.15 dBi")
G_Rx_conv = _p("G_Rx_conv", 10 ** (2.15 / 10), "-", "A", "Sec. V-A", "conventional receiver")
h_abs2 = _p("h_abs2", 1.0, "-", "D", "assumption", "SNR-vs-distance plots are deterministic -> |h|^2 = 1")

# ---- quantities the paper does not give --------------------------------------
V_int = _p("V_int", np.pi * (d_probe / 2) ** 2 * L, "m^3", "D", "assumption",
           "interaction volume = probe 1/e^2 cross-section x L")
N_atoms = _p("N_atoms", N0 * V_int, "-", "B", "N0 * V_int", "needed by Aeff (17) and E_SQL (40)")
theta_mode = _p("theta_mode", "heterodyne", "-", "D", "assumption",
                "eq. (37) branch; superheterodyne / conventional superhet -> heterodyne")
use_hbar_in_theta = _p("use_hbar_in_theta", True, "-", "A", "eq. (37)",
                       "eq. (37) prints hbar*f (Callen-Welton uses h*f); literal choice kept, h variant in sensitivity")
TN_rydberg = _p("TN_rydberg", "TIA", "-", "D", "assumption", "eq. (44): PD + TIA front-end -> 4 kB T B")
F_conv = _p("F_conv", 1.0, "-", "D", "assumption", "noise factor of conventional LNA not given -> 1 (0 dB)")
T2_rule = _p("T2_rule", "2/Gamma_FWHM", "s", "D", "assumption",
             "coherence time of eq. (40) not given; Lorentzian FWHM <-> T2 = 2/Gamma (angular)")
SQL_def = _p("SQL_def", "ex+QPN", "-", "D", "assumption",
             "SQL curves: only extrinsic (BBR) and QPN noise kept, PSN and TN removed")
eps_THD = _p("eps_THD", 0.01, "-", "D", "assumption", "THD tolerance of (56)-(58) not given; 1 %")

# ---- ARC 3.10.2 reference values (class C; recomputed live and checked by run_figs `arc`) --------------
# All-pi chain 6S1/2 m=1/2 -> 6P3/2 -> 47D5/2 -> 48P3/2 (m=1/2): the paper's mu_RF = 1443.459 e a0 is exactly
# this pi dipole, and 'p12 = (2.5 e a0)^2' is the same chain's probe dipole (ARC 2.586 e a0).
E_A0_CODATA = 1.602176634e-19 * 5.29177210903e-11
arc_mu12 = _p("arc_mu12", 2.5857222 * E_A0_CODATA, "C m", "C", "ARC 3.10.2",
              "6S1/2 m1/2 -> 6P3/2 m1/2 (pi) = 2.5857 e a0; repo 4.5022 ~ D2 reduced element (Steck convention 4.4786)")
arc_mu23 = _p("arc_mu23", 0.0186838 * E_A0_CODATA, "C m", "C", "ARC 3.10.2", "6P3/2 m1/2 -> 47D5/2 m1/2 (pi)")
arc_mu_RF = _p("arc_mu_RF", 1443.4817 * E_A0_CODATA, "C m", "C", "ARC 3.10.2", "47D5/2 m1/2 -> 48P3/2 m1/2 (pi)")
arc_f_RF = _p("arc_f_RF", 6.94517001e9, "Hz", "C", "ARC 3.10.2", "47D5/2 -> 48P3/2 (paper 6.9 GHz)")
arc_lambda_p = _p("arc_lambda_p", 852.3473e-9, "m", "C", "ARC 3.10.2", "")
arc_lambda_c = _p("arc_lambda_c", 509.7144e-9, "m", "C", "ARC 3.10.2", "")
arc_gamma2 = _p("arc_gamma2", TWO_PI * 5.222663e6, "rad/s", "C", "ARC 3.10.2", "6P3/2, 1/tau")
arc_gamma3 = _p("arc_gamma3", TWO_PI * 3973.96, "rad/s", "C", "ARC 3.10.2", "47D5/2 at T = 290 K (spont. + BBR)")
arc_gamma4 = _p("arc_gamma4", TWO_PI * 1742.03, "rad/s", "C", "ARC 3.10.2", "48P3/2 at T = 290 K (spont. + BBR)")
