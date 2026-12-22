"""Parameter registry of the 6-level design study (single source of truth).

Classes:  A = printed in one of the two papers (MC-RAQR = Wang et al. JSAC 2026, H = Chen et al. TWC 2026)
          B = derived by a formula,  C = ARC 3.10.2 / CODATA,  D = assumption of this study.
Rates are angular (rad/s); a value "2pi x X" means X Hz.  The ARC literals are recomputed and checked by
`design.py levels`.

Physical chain (stretched states, from the ARC check of MC-RAQR, VALIDATION M-A of mc-raqr-5level):
  |1> 6S1/2 m1/2 -(probe 852 nm, s+)-> |2> 6P3/2 m3/2 -(coupling 510 nm, s+)-> |3> 47D5/2 m5/2
  -(6.945 GHz, down)-> |4> 48P3/2 m3/2 -(37.367 GHz, down)-> |5> 48S1/2 m1/2 -(34.926 GHz, up, s-)-> |6> 48P1/2 m-1/2
"""
import numpy as np

TWO_PI = 2 * np.pi
MHz = TWO_PI * 1e6
REG = {}


def _p(name, value, unit, cls, source, note=""):
    REG[name] = dict(value=value, unit=unit, cls=cls, source=source, note=note)
    return value


E_A0 = 1.602176634e-19 * 5.29177210903e-11
hbar = _p("hbar", 1.054571817e-34, "J s", "C", "CODATA")
eps0 = _p("eps0", 8.8541878128e-12, "F/m", "C", "CODATA")
c = _p("c", 299792458.0, "m/s", "C", "SI")

# ---- cell and lasers: MC-RAQR Sec. V-A (Omega_p, Omega_c self-consistent with w = 0.17 mm, ARC check) ----
L = _p("L", 0.10, "m", "A", "MC-RAQR Sec. V-A", "cell length 10 cm (paper-like variant)")
L_phys = _p("L_phys", 0.01, "m", "A", "Harnessing Sec. IV-B",
            "cell length 1 cm for the physical (transit) variant: with transit the Doppler-free 10-cm cell transmits only "
            "3e-13 of the probe field (MC-RAQR baseline), the 1-cm cell 5.6 %")
N0 = _p("N0", 4.89e16, "m^-3", "A", "MC-RAQR / H", "4.89e10 cm^-3 (both papers)")
Omega_p = _p("Omega_p", 10 * MHz, "rad/s", "A", "MC-RAQR Sec. V-A", "")
Omega_c = _p("Omega_c", 5.04 * MHz, "rad/s", "A", "MC-RAQR Sec. V-A", "")
lambda_p = _p("lambda_p", 852.3473e-9, "m", "C", "ARC 3.10.2", "")
lambda_c = _p("lambda_c", 509.7144e-9, "m", "C", "ARC 3.10.2", "coupling; used only by the Doppler check")

# ---- atomic data, ARC 3.10.2 (stretched chain), T = 290 K ------------------------------------------
STATES = [(6, 0, .5), (6, 1, 1.5), (47, 2, 2.5), (48, 1, 1.5), (48, 0, .5), (48, 1, .5)]
MJ = [.5, 1.5, 2.5, 1.5, .5, -.5]
mu12 = _p("mu12", 3.16685 * E_A0, "C m", "C", "ARC 3.10.2", "6S1/2 m1/2 -> 6P3/2 m3/2")
mu34 = _p("mu34", 1863.5269 * E_A0, "C m", "C", "ARC 3.10.2", "47D5/2 m5/2 - 48P3/2 m3/2 (= MC-RAQR 1863.5)")
mu45 = _p("mu45", 1275.2504 * E_A0, "C m", "C", "ARC 3.10.2", "48P3/2 m3/2 - 48S1/2 m1/2 (= MC-RAQR 1275.23)")
mu56 = _p("mu56", 1081.2 * E_A0, "C m", "C", "ARC 3.10.2", "48S1/2 m1/2 - 48P1/2 m-1/2 (sigma-), chosen |6>, see design.levels")
f34 = _p("f34", 6.94517001e9, "Hz", "C", "ARC 3.10.2", "")
f45 = _p("f45", 37.3665177e9, "Hz", "C", "ARC 3.10.2", "")
f56 = _p("f56", 34.926e9, "Hz", "C", "ARC 3.10.2", "")
gamma2 = _p("gamma2", TWO_PI * 5.222663e6, "rad/s", "C", "ARC 3.10.2", "6P3/2")
gamma_ryd = _p("gamma_ryd", tuple(TWO_PI * np.array([3973.96, 1742.03, 2997.42, 1688.0])), "rad/s", "C", "ARC 3.10.2",
               "1/tau of 47D5/2, 48P3/2, 48S1/2, 48P1/2 at 290 K; decay to |1> (channel changes amplitudes <= 12 %, "
               "mc-raqr-5level VALIDATION M-A)")

# ---- design-study assumptions (class D) -----------------------------------------------------------------
Delta_p = _p("Delta_p", 0.0, "rad/s", "D", "assumption", "resonant probe (both papers)")
Delta_c = _p("Delta_c", 0.0, "rad/s", "D", "assumption", "resonant coupling (EIT condition)")
OMEGA_MW_MAX = _p("OMEGA_MW_MAX", 40 * MHz, "rad/s", "D", "assumption",
                  "upper bound of every microwave Rabi frequency (LO / AUX / dressing); Fig. 7 axes of MC-RAQR end at ~40 MHz")
DELTA_MW_MAX = _p("DELTA_MW_MAX", 30 * MHz, "rad/s", "D", "assumption", "upper bound of every microwave detuning (Fig. 7 Delta_a axis)")
readout = _p("readout", "BCOD opt phase", "-", "D", "assumption",
             "balanced coherent optical detection with phase-locked local optical field (MC-RAQR (13)-(14)); "
             "probe field n = 1 + chi/2; intensity read-out reported as a variant")
F_GRID = np.logspace(2, 8.3, 200)          # Hz, modulation frequencies of the transfer function

# ---- transit relaxation (repo model, configureRAQR.m "Transit": every level -> |1> at gamma_t) -----------
kB = _p("kB", 1.380649e-23, "J/K", "C", "CODATA")
m_Cs = _p("m_Cs", 132.905451961 * 1.66053906660e-27, "kg", "C", "CODATA / NIST", "")
T = _p("T", 290.0, "K", "D", "assumption", "cell temperature (MC-RAQR noise temperature 290 K; not stated for the cell)")
w_beam = _p("w_beam", 0.17e-3, "m", "D", "ARC check (mc-raqr-5level M5)",
            "1/e^2 radius that reproduces BOTH printed Omega_p (3.8 uW) and Omega_c (17 mW); paper prints '1.7 mm'")
v_mean = _p("v_mean", float(np.sqrt(8 * kB * T / (np.pi * m_Cs))), "m/s", "B", "sqrt(8 kB T/(pi m))", "")
gamma_transit = _p("gamma_transit", v_mean / (w_beam * np.sqrt(2 * np.log(2))), "rad/s", "B",
                   "repo configureRAQR.m (Transit)", "v_mean/(w sqrt(2 ln2)); NOT in either paper; 0 = paper-like variant")

# ---- shot-noise-limited read-out (figure of merit) ------------------------------------------------------
P_probe = _p("P_probe", 3.8e-6, "W", "A", "MC-RAQR Sec. V-A", "")
photon_flux = _p("photon_flux", P_probe / (6.62607015e-34 * c / lambda_p), "1/s", "B", "P_probe/(h nu)", "")
E_sig = _p("E_sig", (1e-3, 1e-5), "V/m", "D", "assumption", "signal field amplitudes for the capacity figure of merit")
SNR_RULE = _p("SNR_rule", "4 Phi |kappa_E(f)|^2 E^2 / B", "-", "D", "assumption",
              "coherent (BCOD) detection limited by probe/LO shot noise, unit efficiency, flat signal PSD over [0, B], "
              "ideal equalisation (water-filling not used)")

# ---- full noise budget (ladder6.noise); every value class D unless stated ---------------------------------
eta_pd = _p("eta_pd", 0.8, "-", "D", "repo configureRAQR.m (eta)", "photodiode quantum efficiency; shot noise x 1/eta")
P_LO_opt = _p("P_LO_opt", 1e-3, "W", "D", "assumption", "optical LO power of the balanced detector (sets LO shot noise vs electronics)")
CMRR_dB = _p("CMRR_dB", 25.0, "dB", "D", "assumption", "common-mode rejection of the balanced detector (LO intensity noise)")
RIN_dB = _p("RIN_dB", -140.0, "dB/Hz", "D", "repo sim_noise.m", "one-sided relative intensity noise of probe, coupling and optical LO lasers")
TIA_in = _p("TIA_in", 1.8e-12, "A/sqrt(Hz)", "D", "repo sim_noise.m (DHPCA-100)", "TIA input current noise, one-sided")
TIA_vn = _p("TIA_vn", 2.8e-9, "V/sqrt(Hz)", "D", "repo sim_noise.m (DHPCA-100)", "TIA input voltage noise, one-sided")
PD_Rs = _p("PD_Rs", 1e3, "Ohm", "D", "repo sim_noise.m", "photodiode bias resistor (Johnson noise 4kT/Rs)")
TIA_Zin = _p("TIA_Zin", 60.0, "Ohm", "D", "repo sim_noise.m", "")
linewidth = _p("linewidth", 10e3, "Hz", "D", "assumption",
               "Lorentzian (white-FM) linewidth of probe and coupling lasers, independent; S_Delta = 4 pi dnu (rad/s)^2/Hz; swept 0.1-100 kHz")
dL_path = _p("dL_path", 0.1, "m", "D", "assumption", "probe / optical-LO path mismatch of the BCOD (residual laser phase noise)")
L_MW_dBc = _p("L_MW_dBc", -140.0, "dBc/Hz", "D", "assumption",
              "AM and PM noise of every microwave source (LO, AUX, dressing) at MHz offsets; relative PSD 2 x 10^(L/10)")
T_BBR = _p("T_BBR", T, "K", "D", "assumption", "isotropic thermal field at the cell (Rayleigh-Jeans, one spherical component = 1/3)")
