"""Physics + link model of the Harnessing paper, built on the shared N-level core.

Equation numbers refer to the paper.  All rates in rad/s.
"""
from __future__ import annotations

import numpy as np
from scipy.special import i0e, i1e, exp1, erfc

from . import nl
from . import params as P

TWO_PI = 2 * np.pi
kp = TWO_PI / P.lambda_p
CONST = dict(eps0=P.eps0, hbar=P.hbar)


# =========================================================================== #
# 1. Quantum model (eq. 5-7): 4-level ladder, Doppler-free (single atom, like QuTiP)
# =========================================================================== #
def operators(Omega_RF, Dc=0.0, Dp=0.0, Drf=0.0, g3=P.gamma3, g4=P.gamma4,
              Omega_p=P.Omega_p, Omega_c=P.Omega_c):
    """H (eq. 6) and collapse operators reproducing the Lindblad matrix (eq. 7):
    |2>->|1> (gamma2), |3>->|2> (gamma3), |4>->|3> (gamma4); gamma_ij = (gamma_i+gamma_j)/2."""
    H = nl.ladder_hamiltonian([Omega_p, Omega_c, Omega_RF],
                              [0.0, -Dp, -(Dp + Dc), -(Dp + Dc + Drf)])
    c = [nl.decay_op(4, 1, 0, P.gamma2)]
    if g3:
        c.append(nl.decay_op(4, 2, 1, g3))
    if g4:
        c.append(nl.decay_op(4, 3, 2, g4))
    return H, c


def rho21(Omega_RF, Dc=0.0, **kw):
    H, c = operators(Omega_RF, Dc, **kw)
    return nl.steady_state(nl.liouvillian(H, c), check=False).rho[1, 0]


def chi(r21, Omega_p=P.Omega_p):
    """eq. (4): chi = C0 rho21, C0 = -2 N0 mu12^2/(eps0 hbar Omega_p)  (repo sign convention:
    absorption <=> Im rho21 < 0 <=> Im chi > 0)."""
    return nl.susceptibility(r21, P.N0, P.mu12, Omega_p, CONST)


def pout(r21, P_in=P.P_in):
    """eq. (2): P_out = P_in exp(-kp L Im chi)."""
    return P_in * np.exp(-kp * P.L * np.imag(chi(r21)))


def pout_vs(Omega_RF_arr, Dc_arr, **kw):
    """P_out on a grid (len(Omega_RF_arr), len(Dc_arr))."""
    out = np.empty((len(Omega_RF_arr), len(Dc_arr)))
    for i, Om in enumerate(Omega_RF_arr):
        for j, dc in enumerate(Dc_arr):
            out[i, j] = pout(rho21(Om, dc, **kw))
    return out


def eit_fwhm(Dc_span=TWO_PI * 30e6, n=3001, **kw):
    """FWHM (rad/s, in coupling detuning) of the EIT transparency dip of |Im rho21| at Omega_RF = 0.
    Depth measured from the off-resonant value |Im rho21|(Dc_span)."""
    Dc = np.linspace(-Dc_span, Dc_span, n)
    a = np.array([abs(np.imag(rho21(0.0, d, **kw))) for d in Dc])
    base, bottom = a[0], a.min()
    half = bottom + 0.5 * (base - bottom)
    inside = Dc[a <= half]
    return inside.max() - inside.min(), Dc, a


# =========================================================================== #
# 2. Analytical LO-dressed model (eq. 27-28, 53-58, 75-83)
# =========================================================================== #
Abar = P.gamma2 * P.Omega_p / (P.gamma2 ** 2 + 2 * P.Omega_p ** 2)                       # eq. (28)
Gamma4 = P.Omega_p * np.sqrt(2 * (P.Omega_c ** 2 + P.Omega_p ** 2) / (2 * P.Omega_p ** 2 + P.gamma2 ** 2))
Gamma3_hwhm = (P.Omega_c ** 2 + P.Omega_p ** 2) / (2 * np.sqrt(P.gamma2 ** 2 + 2 * P.Omega_p ** 2))  # eq. (77)
C0_abs = 2 * P.N0 * P.mu12 ** 2 / (P.eps0 * P.hbar * P.Omega_p)
alpha = kp * P.L * C0_abs * Abar                                                           # alpha = kp L C0 Abar


def Lam(a, b=Gamma4):
    return b ** 2 / (b ** 2 + a ** 2)


def dLam(a, b=Gamma4, order=1):
    """Derivatives of the normalised Lorentzian Lambda(a,b) w.r.t. a."""
    if order == 1:
        return -2 * b ** 2 * a / (b ** 2 + a ** 2) ** 2
    if order == 2:
        return -2 * b ** 2 * (b ** 2 - 3 * a ** 2) / (b ** 2 + a ** 2) ** 3
    if order == 3:
        return 24 * b ** 2 * a * (b ** 2 - a ** 2) / (b ** 2 + a ** 2) ** 4
    raise ValueError


def rho21_eq27(Om_tot):
    """eq. (27) (all resonant, gamma3 = gamma4 = 0), magnitude form |Im rho21| = Abar (1 - Lambda)."""
    g2, Op, Oc = P.gamma2, P.Omega_p, P.Omega_c
    return g2 * Op * Om_tot ** 2 / (g2 ** 2 * Om_tot ** 2 + 2 * Op ** 2 * (Oc ** 2 + Op ** 2 + Om_tot ** 2))


def P0bar(Om_LO):
    return P.P_in * np.exp(-alpha) * np.exp(alpha * Lam(Om_LO))


def kappa_analytic(Om_LO):
    """kappa = alpha * P0bar * kappa_rho (eq. 28), magnitude, W per (rad/s)."""
    return alpha * P0bar(Om_LO) * abs(dLam(Om_LO))


Omega_LO_opt = Gamma4 / np.sqrt(3)                                                        # eq. (79)
Omega_LO_opt_eq83 = np.sqrt(Abar - 1 + np.sqrt(Abar ** 2 - 2 * Abar + 4)) * Omega_LO_opt  # eq. (83)


def kappa_numeric(Om_LO, rel=1e-4, **kw):
    """|dP_out/dOmega| at Omega_total = Om_LO from the full master equation (Doppler-free)."""
    h = Om_LO * rel
    return abs(pout(rho21(Om_LO + h, **kw)) - pout(rho21(Om_LO - h, **kw))) / (2 * h)


def harmonics(Om_LO, Om_RF, n_t=256, n_harm=4, exact_envelope=True, **kw):
    """Quasi-static P_out(t) over one beat period (Delta_f << atomic bandwidth) and its harmonics.
    Omega_total = |Omega_LO + Omega_RF e^{j theta}|  (exact, eq. 25) or Omega_LO + Omega_RF cos theta (eq. 26).
    Returns complex harmonic amplitudes P_k (k = 1..n_harm) with P_out = P_dc + sum Re{P_k e^{jk theta}}."""
    th = TWO_PI * np.arange(n_t) / n_t
    if exact_envelope:
        Om = np.abs(Om_LO + Om_RF * np.exp(1j * th))
    else:
        Om = Om_LO + Om_RF * np.cos(th)
    p = np.array([pout(rho21(o, **kw)) for o in Om])
    F = np.fft.fft(p) / n_t
    return p.mean(), 2 * F[1:n_harm + 1], p, th


def ldr_bounds(Om_LO, eps=P.eps_THD):
    """Upper limits of the linear dynamic range.
    eq. (57) paper: 4 eps |L'|/|L''|; eq. (58) paper: sqrt(6 eps |L'|/|L'''|).
    corrected 3rd order (cos^3 = (3cos + cos3)/4):  sqrt(24 eps |L'|/|L'''|)."""
    l1, l2, l3 = abs(dLam(Om_LO, order=1)), abs(dLam(Om_LO, order=2)), abs(dLam(Om_LO, order=3))
    return dict(second_eq57=4 * eps * l1 / l2 if l2 > 0 else np.inf,
                third_eq58=np.sqrt(6 * eps * l1 / l3),
                third_corrected=np.sqrt(24 * eps * l1 / l3))


# =========================================================================== #
# 3. Link budget (eq. 14-17)
# =========================================================================== #
def flux(d):
    """eq. (15): S = P_Tx G_Tx / (4 pi d^2)  [W/m^2]."""
    return P.P_Tx * P.G_Tx / (4 * np.pi * d ** 2)


def E_field(d):
    """Peak field from the flux, S = E^2/(2 Z0)."""
    return np.sqrt(2 * P.Z0 * flux(d))


def Omega_RF_of_d(d):
    return P.mu_RF * E_field(d) / P.hbar                                                  # eq. (12)


def A_eff_rydberg(Gamma_fwhm, N_atoms=P.N_atoms, f=P.f_RF):
    """eq. (17): A_eff = 2 Z0 N_atoms mu_RF^2 omega_RF / (hbar Gamma_FWHM)."""
    return 2 * P.Z0 * N_atoms * P.mu_RF ** 2 * (TWO_PI * f) / (P.hbar * Gamma_fwhm)


A_eff_conv = P.G_Rx_conv * (P.c / P.f_RF) ** 2 / (4 * np.pi)   # paper: lambda^2/(4 pi); x G_Rx (see registry)


def P_rx_conv(d):
    """eq. (14) Friis."""
    lam = P.c / P.f_RF
    return P.P_Tx * P.G_Tx * P.G_Rx_conv * (lam / (4 * np.pi * d)) ** 2


# =========================================================================== #
# 4. Noise (eq. 36-47)
# =========================================================================== #
def nef_ex(f=P.f_RF, T=P.T, mode=P.theta_mode, use_hbar=P.use_hbar_in_theta):
    """eq. (36)-(38): external (BBR + vacuum) noise-equivalent field [V/m/sqrt(Hz)]."""
    q = P.hbar if use_hbar else P.h
    nth = 1 / np.expm1(q * f / (P.kB * T))     # eq. (38) as printed (hbar f / kB T)
    theta = q * f * ((0.5 * nth + 0.5) if mode == "homodyne" else (2 * nth + 1))
    return np.sqrt(16 * np.pi * f ** 2 / (3 * P.eps0 * P.c ** 3) * theta)


def sigma2_ex(A_eff, Bw=P.B, **kw):
    return nef_ex(**kw) ** 2 / (2 * P.Z0) * A_eff * Bw                                    # eq. (39)


def E_sql(T2, N_atoms=P.N_atoms):
    return P.hbar / (P.mu_RF * np.sqrt(N_atoms * T2))                                     # eq. (40)


def sigma2_qpn(A_eff, T2, Bw=P.B):
    return E_sql(T2) ** 2 * A_eff * Bw / (2 * P.Z0)                                       # eq. (41)


def sigma2_psn(P_opt, Bw=P.B):
    I = P.eta_eff * P.e / (P.h * (P.c / P.lambda_p)) * abs(P_opt)                         # eq. (42), 2 pi hbar = h
    return 2 * P.e * Bw * I                                                               # eq. (43)


def sigma2_tn(kind="TIA", F=1.0, Bw=P.B):
    return 4 * P.kB * P.T * Bw if kind == "TIA" else F * P.kB * P.T * Bw                  # eq. (44)


# =========================================================================== #
# 5. SNR (eq. 46-52), MI (59-60), SER
# =========================================================================== #
def G_of_R(R, variant="paper"):
    """eq. (49) 'paper': R^2/(1 + 1/(2R^2)).
    'penalty': 1/(1 + 1/(2R^2)) -> tends to 1 for R>>1 (what the text after eq. (50) claims)."""
    base = 1 / (1 + 1 / (2 * R ** 2))
    return R ** 2 * base if variant == "paper" else base


def snr_lofree(d, Gamma_fwhm, G_Ry, sql=False, G_variant="paper", T2=None):
    """eq. (46) + (50).  G_Ry = dP_out/dE_RF (eq. 45) at the operating point."""
    Aeff = A_eff_rydberg(Gamma_fwhm)
    T2 = 2 / Gamma_fwhm if T2 is None else T2
    PRx = flux(d) * Aeff                                                                  # eq. (16)
    s_ex, s_q = sigma2_ex(Aeff), sigma2_qpn(Aeff, T2)
    G2, D2 = P.G_LNA ** 2, P.D_resp ** 2
    noise = G_Ry ** 2 * D2 * G2 * s_ex + D2 * G2 * s_q
    if not sql:
        noise = noise + G2 * sigma2_psn(P.P_in) + sigma2_tn("TIA")
    R = Omega_RF_of_d(d) / Gamma_fwhm
    return PRx * P.h_abs2 / noise * (P.mu_RF / (P.hbar * Gamma_fwhm)) ** 2 * G_of_R(R, G_variant), R


def snr_lodressed(PRx, Gamma_fwhm, kappa, P_dc, sql=False, thd2=0.0, T2=None):
    """eq. (47) + (52); optional distortion term (adaptive kappa): SNDR^-1 = SNR^-1 + THD^2."""
    Aeff = A_eff_rydberg(Gamma_fwhm)
    T2 = 2 / Gamma_fwhm if T2 is None else T2
    G, D2 = P.G_LNA, P.D_resp ** 2
    sig = G * P.R_L * D2 * kappa ** 2 * (P.mu_RF / P.hbar) ** 2 * PRx * P.h_abs2
    noise = kappa ** 2 * D2 * G ** 2 * sigma2_ex(Aeff) + D2 * G ** 2 * sigma2_qpn(Aeff, T2)
    if not sql:
        noise = noise + G ** 2 * sigma2_psn(P_dc) + sigma2_tn("TIA")
    snr = sig / noise
    return 1 / (1 / snr + thd2)


def snr_conv(PRx):
    """Sec. V-A: SNR_conv = G_LNA P_Rx |h|^2 / (G_LNA^2 sigma_ex^2 + sigma_TN^2)  (literal)."""
    noise = P.G_LNA ** 2 * sigma2_ex(A_eff_conv) + sigma2_tn("LNA", P.F_conv)
    return P.G_LNA * PRx * P.h_abs2 / noise


def mi_lofree_bits(snr):
    """eq. (59) (nats) with r = SNR, converted to bits.  Exponentially scaled Bessel for stability."""
    r = np.asarray(snr, dtype=float)
    lnI0 = np.log(i0e(r)) + r
    nats = 0.5 * np.log(np.pi * (r + 1) / 2) - lnI0 + r * i1e(r) / i0e(r)
    return nats / np.log(2)


def mi_lodressed_bits(snr, literal=False):
    """eq. (60): e^{1/SNR} E1(1/SNR) x ln2 as printed; correct Rayleigh ergodic capacity is x log2(e)."""
    x = 1 / np.asarray(snr, dtype=float)
    with np.errstate(over="ignore", invalid="ignore"):
        val = np.exp(x) * exp1(x)    # nats
    big = x > 50                     # asymptotic e^x E1(x) ~ (1/x)(1 - 1/x + 2/x^2)
    val = np.where(big, (1 / x) * (1 - 1 / x + 2 / x ** 2), val)
    return val * np.log(2) if literal else val / np.log(2)


def Q(x):
    return 0.5 * erfc(x / np.sqrt(2))


def ser_pam(M, snr):
    """Proakis (5.246) style, SNR = average symbol energy / N0-equivalent."""
    return 2 * (M - 1) / M * Q(np.sqrt(6 * snr / (M ** 2 - 1)))


def ser_qam(M, snr):
    """Square M-QAM exact; for odd log2 M (non-square) the standard upper bound 4 Q(sqrt(3 SNR/(M-1)))."""
    k = int(round(np.log2(M)))
    if k % 2 == 0:
        p = 2 * (1 - 1 / np.sqrt(M)) * Q(np.sqrt(3 * snr / (M - 1)))
        return 1 - (1 - p) ** 2
    return np.minimum(1.0, 4 * Q(np.sqrt(3 * snr / (M - 1))))
