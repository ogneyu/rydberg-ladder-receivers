"""MC-RAQR physics + signal model (Wang et al., IEEE JSAC 2026).

Levels (0-based in code): |1>=6S1/2 (0), |2>=6P3/2 (1), |3>=47D5/2 (2), |4>=48P3/2 (3), |5>=48S1/2 (4).
Ladder couplings: Omega_p (1-2), Omega_c (2-3), Omega_a = AUX (3-4), Omega_z = MFC + signal (4-5).
Eq. (6):  H/hbar = 1/2 [[0,Op,0,0,0],[Op,A,Oc,0,0],[0,Oc,B,Oa,0],[0,0,Oa,C,Oz],[0,0,0,Oz,D]]
          A=-2Dp, B=-2(Dp+Dc), C=-2(Dp+Dc-Da), D=-2(Dp+Dc-Da-Dx).
Eq. (9):  only spontaneous decay |2> -> |1> at gamma2.
"""
import numpy as np

from . import nl
from . import params as P

MHz = P.MHz


# --------------------------------------------------------------------------- #
# 5-level model (eq. 6, 8, 9)
# --------------------------------------------------------------------------- #
def energies5(Dp, Dc, Da, Dx):
    return [0.0, -Dp, -(Dp + Dc), -(Dp + Dc - Da), -(Dp + Dc - Da - Dx)]


def operators5(Oz, Oa, Da, Dc=P.Delta_c, Dx=P.Delta_x, Dp=P.Delta_p,
               Op=P.Omega_p, Oc=P.Omega_c, g2=P.gamma2, g_ryd=0.0, ryd_to="ground"):
    """H/hbar and collapse ops. g_ryd adds decay of |3>,|4>,|5> (not in eq. 9): a scalar (same rate for all)
    or a tuple (g3, g4, g5), e.g. P.arc_gamma_ryd.  ryd_to = "ground" (-> |1>) or "cascade" (|k> -> |k-1>)."""
    H = nl.ladder_hamiltonian([Op, Oc, Oa, Oz], energies5(Dp, Dc, Da, Dx))
    c_ops = [nl.decay_op(5, 1, 0, g2)] + _ryd_ops(5, g_ryd, ryd_to)
    return H, c_ops


def _ryd_ops(N, g_ryd, ryd_to):
    g = np.broadcast_to(np.asarray(g_ryd, dtype=float), (N - 2,)) if np.ndim(g_ryd) == 0 else np.asarray(g_ryd)[:N - 2]
    return [nl.decay_op(N, k, 0 if ryd_to == "ground" else k - 1, gk) for k, gk in zip(range(2, N), g) if gk > 0]


def steady5(Oz, Oa, Da, **kw):
    H, c = operators5(Oz, Oa, Da, **kw)
    L = nl.liouvillian(H, c)
    return nl.steady_state(L), L


def rho21_5(Oz, Oa, Da, **kw):
    return steady5(Oz, Oa, Da, **kw)[0].rho[1, 0]


# --------------------------------------------------------------------------- #
# 4-level "conventional RAQR" (single LO on |3>-|4>), same decay model (eq. 9 restricted)
# --------------------------------------------------------------------------- #
def operators4(O_rf, Drf=0.0, Dc=P.Delta_c, Dp=P.Delta_p, Op=P.Omega_p, Oc=P.Omega_c, g2=P.gamma2, g_ryd=0.0,
               ryd_to="ground"):
    H = nl.ladder_hamiltonian([Op, Oc, O_rf], [0.0, -Dp, -(Dp + Dc), -(Dp + Dc + Drf)])
    return H, [nl.decay_op(4, 1, 0, g2)] + _ryd_ops(4, g_ryd, ryd_to)


# --------------------------------------------------------------------------- #
# Closed form (10) with the coefficients of Appendix B
# --------------------------------------------------------------------------- #
def appB_coeffs(Dc, Da, Dx, Oa, Op=P.Omega_p, Oc=P.Omega_c, g=P.gamma2, Ds=None, fix_degree=False,
                fix_duplicate=False, variant=None):
    """Coefficients (46)-(53) transcribed as printed.

    Ds        : the undefined symbol Delta_s of (53); default = Dx.
    fix_degree: replace the four inhomogeneous (degree-7) terms of (53)
                -512 Da Dc^4 Op^2, -256 Da Dc^4 g^2, -256 Dc^4 Ds Op^2, -128 Dc^4 Ds g^2
                by Dc^5 (binomial pattern of 128(Da-Dc)^4 Dc^2 etc.).
    fix_duplicate: the term -64 Dc^2 Ds^2 Oa^2 Op^2 is printed twice; keep it once.
    variant   : "printed" | "degree" (fix_degree) | "corrected" (= exact polynomial identified from
                the master equation for Omega_z > 0, VALIDATION M-B: degree fix + duplicate + one
                missing term +32 Dc^4 Oc^2 Op^2).  NB: rho21 is discontinuous at Omega_z = 0
                (no decay of |3>,|4>,|5> -> population trapping), (10) is the Omega_z -> 0+ branch.
    Convention: (10) equals conj(rho21) of the core (rho21 = <2|rho|1>), i.e. the paper's rho21 = <1|rho|2>.
    """
    if variant is not None:
        fix_degree = variant in ("degree", "corrected")
        fix_duplicate = variant == "corrected"
    a, c, x, A, P_, C, g_ = Da, Dc, Dx, Oa, Op, Oc, g
    s = Dx if Ds is None else Ds
    K = -4 * c ** 2 + 4 * a * c + A ** 2
    X = (a - c + x)
    ob = [
        -2 * c * C ** 2 * P_,                                                     # o1bar (46)
        2 * C ** 2 * P_ * (-8 * c ** 2 + 8 * a * c + A ** 2) * X,                  # o2bar (47)
        -8 * C ** 2 * P_ * (a - c) * K * X ** 2,                                   # o3bar
        4 * c ** 2 * P_ * g_,                                                      # o4bar (48)
        -8 * c * P_ * g_ * K * X,                                                  # o5bar (49)
        4 * P_ * g_ * K ** 2 * X ** 2,                                             # o6bar (50)
    ]
    o1 = 8 * c**2 * P_**2 + 4 * c**2 * g_**2 + C**4 + 2 * C**2 * P_**2 + P_**4  # (51)
    o2 = -2 * (32*a**2*c**2*P_**2 + 16*a**2*c**2*g_**2 + 4*a**2*C**4 + 8*a**2*C**2*P_**2 + 4*a**2*P_**4
               - 64*a*c**3*P_**2 - A**2*P_**4 - 32*a*c**3*g_**2 + 32*x*a*c**2*P_**2 + 16*x*a*c**2*g_**2
               + 8*a*c*A**2*P_**2 + 4*a*c*A**2*g_**2 - 8*a*c*C**4 - 16*a*c*C**2*P_**2 - 8*a*c*P_**4
               + 4*x*a*C**4 + 8*x*a*C**2*P_**2 + 4*x*a*P_**4 + 32*c**4*P_**2 + 16*c**4*g_**2
               - 32*x*c**3*P_**2 - 16*x*c**3*g_**2 - 8*c**2*A**2*P_**2 - 4*c**2*A**2*g_**2 + 4*c**2*C**4
               - A**2*C**2*P_**2 + 8*c**2*C**2*P_**2 + 8*x*c*A**2*P_**2 + 4*x*c*A**2*g_**2
               - 4*x*c*C**4 - 8*x*c*C**2*P_**2 - 4*x*c*P_**4)                               # (52)
    c4 = c ** 5 if fix_degree else c ** 4      # the four suspicious terms
    dup = 1 if fix_duplicate else 2
    o3 = (128*a**4*c**2*P_**2 + 64*a**4*c**2*g_**2 + 16*a**4*C**4 + 32*a**4*C**2*P_**2 + 16*a**4*P_**4
          - 512*a**3*c**3*P_**2 + 256*a**3*c**2*s*P_**2 + 128*a**3*c**2*s*g_**2
          + 64*a**3*c*A**2*P_**2 - 256*a**3*c**3*g_**2 + 768*a**2*c**4*P_**2
          - 64*a**3*c*C**4 - 128*a**3*c*C**2*P_**2 + 384*a**2*c**4*g_**2
          + 32*a**3*s*C**4 + 64*a**3*s*C**2*P_**2 + 32*a**3*s*P_**4
          - 384*a**2*c**3*s*g_**2 + 128*a**2*c**2*s**2*P_**2
          + 64*a**2*c**2*s**2*g_**2 - 192*a**2*c**2*A**2*P_**2
          - 96*a**2*c**2*A**2*g_**2 + 96*a**2*c**2*C**4 + A**4*P_**4
          + 192*a**2*c**2*C**2*P_**2 + 128*a**2*c**2*P_**4
          + 128*a**2*c*s*A**2*P_**2 + 64*a**2*c*s*A**2*g_**2
          - 96*a**2*c*s*C**4 - 192*a**2*c*s*C**2*P_**2
          - 96*a**2*c*s*P_**4 + 16*a**2*s**2*C**4 + 32*a**2*s**2*C**2*P_**2
          + 16*a**2*s**2*P_**4 + 8*a**2*A**4*P_**2 + 4*a**2*A**4*g_**2
          + 8*a**2*A**2*C**2*P_**2 + 8*a**2*A**2*P_**4 - 512*a*c4*P_**2
          - 256*a*c4*g_**2 + 768*a*c**4*s*P_**2
          - 256*a*c**3*s**2*P_**2 - 128*a*c**3*s**2*g_**2
          + 192*a*c**3*A**2*P_**2 + 96*a*c**3*A**2*g_**2
          - 128*a*c**3*C**2*P_**2 - 128*a*c**3*P_**4
          - 256*a*c**2*s*A**2*P_**2 - 128*a*c**2*s*A**2*g_**2
          + 96*a*c**2*s*C**4 + 192*a*c**2*s*C**2*P_**2
          + 128*a*c**2*s*P_**4 + 64*a*c*s**2*A**2*P_**2
          + 32*a*c*s**2*A**2*g_**2 - 32*a*c*s**2*C**4
          - 64*a*c*s**2*C**2*P_**2 - 32*a*c*s**2*P_**4
          - 16*a*c*A**4*P_**2 - 8*a*c*A**4*g_**2 + 384*a*c**4*s*g_**2
          - 8*a*c*A**2*P_**4 + 16*a*s*A**4*P_**2 + 8*a*s*A**4*g_**2
          + 16*a*s*A**2*C**2*P_**2 + 16*a*s*A**2*P_**4
          + 64*c**6*g_**2 - 256*c4*s*P_**2 - 128*c4*s*g_**2
          + 128*c**4*s**2*P_**2 + 64*c**4*s**2*g_**2 - 64*c**4*A**2*P_**2
          - 32*c**4*A**2*g_**2 + 16*c**4*C**4 + 16*c**2*s**2*C**4
          + 128*c**3*s*A**2*P_**2 + 64*c**3*s*A**2*g_**2
          - 64*c**3*s*C**2*P_**2 - 64*c**3*s*P_**4 - 32*c**2*s**2*A**2*g_**2
          + 32*c**2*s**2*P_**4 + 8*c**2*A**4*P_**2 + 4*c**2*A**4*g_**2
          + 8*c**2*A**2*C**2*P_**2 - 16*c*s*A**4*P_**2 - 64*a*c**3*C**4
          - 16*c*s*A**2*C**2*P_**2 - 16*c*s*A**2*P_**4
          + 4*s**2*A**4*g_**2 + 8*s**2*A**2*C**2*P_**2 + 8*s**2*A**2*P_**4
          + 32*a**3*c*A**2*g_**2 - 64*a**3*c*P_**4 + 32*c**2*s**2*C**2*P_**2
          - 16*a*c*A**2*C**2*P_**2 + 128*c**6*P_**2 + 48*c**4*P_**4
          - 32*c**3*s*C**4 - dup*64*c**2*s**2*A**2*P_**2
          - 8*c*s*A**4*g_**2 + 8*s**2*A**4*P_**2 - 768*a**2*c**3*s*P_**2)          # (53)
    if variant == "corrected":   # terms that differ from the exact polynomial (s = Dx)
        o3 = o3 + 32*c**4*C**2*P_**2          # missing term (identified, VALIDATION M-B)
    return ob, (o1, o2, o3)


def rho21_eq10(Oz, Dc, Da, Dx, Oa, **kw):
    ob, (o1, o2, o3) = appB_coeffs(Dc, Da, Dx, Oa, **kw)
    z2 = Oz ** 2
    den = o1 * z2 ** 2 + o2 * z2 + o3
    return (ob[0] * z2 ** 2 + ob[1] * z2 + ob[2] + 1j * (ob[3] * z2 ** 2 + ob[4] * z2 + ob[5])) / den


def fit_rational(Oz_samples, rho_samples):
    """Least-squares fit rho21 = (n2 z^4 + n1 z^2 + n0)/(z^4 + e1 z^2 + e0), z=Oz/Omega_ref.
    Used to read the TRUE coefficients of (10) off the master equation (normalised by o1)."""
    z2 = np.asarray(Oz_samples) ** 2
    r = np.asarray(rho_samples)
    # r (z4 + e1 z2 + e0) = n2 z4 + n1 z2 + n0  -> linear in (n2,n1,n0,e1,e0); e1,e0 real
    A = np.column_stack([z2 ** 2, z2, np.ones_like(z2), -r * z2, -r]).astype(complex)
    b = r * z2 ** 2
    # split real/imag, enforce e1,e0 real
    Ar = np.vstack([np.column_stack([A[:, :3].real, -A[:, :3].imag, A[:, 3:].real]),
                    np.column_stack([A[:, :3].imag, A[:, :3].real, A[:, 3:].imag])])
    br = np.concatenate([b.real, b.imag])
    sol = np.linalg.lstsq(Ar, br, rcond=None)[0]
    n = sol[:3] + 1j * sol[3:6]
    return n, sol[6:]


# --------------------------------------------------------------------------- #
# Optical read-out, eq. (10)-(12), (19)
# --------------------------------------------------------------------------- #
C_chi = -2 * P.N0 * P.mu12 ** 2 / (P.eps0 * P.hbar * P.Omega_p)     # chi = C rho21
kp = 2 * np.pi / P.lambda_p


def chi_of(rho):
    return C_chi * rho


# --------------------------------------------------------------------------- #
# Small-signal transfer function (atomic instantaneous bandwidth)
# --------------------------------------------------------------------------- #
def transfer5(f, Oy, Oa, Da, **kw):
    """Complex gain of rho21 (Re and Im) for a small real AM of Omega_z around Omega_y at frequency f (Hz).
    Returns (G_re, G_im) normalised by their DC values' moduli."""
    H, c = operators5(Oy, Oa, Da, **kw)
    L0 = nl.liouvillian(H, c)
    rho0 = nl.steady_state(L0).rho
    W = nl.coupling_operator(5, 3, 4)
    w = 2 * np.pi * np.atleast_1d(f)
    return nl.am_gain(L0, rho0, W, w, 1, 0, "real"), nl.am_gain(L0, rho0, W, w, 1, 0, "imag")


def transfer4(f, O_lo, **kw):
    H, c = operators4(O_lo, **kw)
    L0 = nl.liouvillian(H, c)
    rho0 = nl.steady_state(L0).rho
    W = nl.coupling_operator(4, 2, 3)
    w = 2 * np.pi * np.atleast_1d(f)
    return nl.am_gain(L0, rho0, W, w, 1, 0, "real"), nl.am_gain(L0, rho0, W, w, 1, 0, "imag")


def bcod_tf(Gre, Gim, chi0, phi_l=P.phi_l, literal=False, phase="paper", C=None):
    """Small-signal gain of the BCOD output (13) w.r.t. Omega_z, in units of chi per (rad/s).

    Probe field after the cell: E = E0 exp(s kpL(-Im chi + j Re chi)), s = 1/2 (physical: n = 1 + chi/2)
    or s = 1 (literal eq. (11)).  v ~ |E| cos(phi_l - phi_p),  phi_p = s kpL Re chi.
    dv/dOmega ~ |E| s kpL [ -Im chi' cos(D) + Re chi' sin(D) ],  D = phi_l - phi_p.
    phase = "paper": phi_l = 0 (Sec. V-A) -> D = -phi_p;  "opt": D chosen to maximise the DC gain
    (phase-locked local optical signal), i.e. the |chi'| = A_tilde term of (14) without the cosine.
    Gre, Gim: d Re rho21 / d Omega, d Im rho21 / d Omega (core convention), arrays over f."""
    sfac = 1.0 if literal else 0.5
    C = C_chi if C is None else C          # C: chi = C rho21 (override for other mu12); chi0 must use the same C
    phi_p = P.phi_0 + sfac * kp * P.L * chi0.real
    dIm, dRe = C * np.asarray(Gim), C * np.asarray(Gre)
    if phase == "opt":
        D = np.arctan2(dRe[0].real, -dIm[0].real)        # aligns the DC gain
    else:
        D = phi_l - phi_p
    amp = np.exp(-sfac * kp * P.L * chi0.imag)
    return amp * sfac * kp * P.L * (-dIm * np.cos(D) + dRe * np.sin(D)), D


def output_tf5(f, Oy, Oa, Da, phase="opt", literal=False, C=None, **kw):
    C = C_chi if C is None else C
    Gr, Gi = transfer5(f, Oy, Oa, Da, **kw)
    chi0 = C * rho21_5(Oy, Oa, Da, **kw)
    return bcod_tf(Gr, Gi, chi0, phase=phase, literal=literal, C=C)[0]


def output_tf4(f, O_lo, phase="opt", literal=False, C=None, **kw):
    C = C_chi if C is None else C
    Gr, Gi = transfer4(f, O_lo, **kw)
    H, c = operators4(O_lo, **kw)
    chi0 = C * nl.steady_state(nl.liouvillian(H, c)).rho[1, 0]
    return bcod_tf(Gr, Gi, chi0, phase=phase, literal=literal, C=C)[0]


def kappa_rel(Oy, Oa, Da, B=1, phase="opt", literal=False, C=None, **kw):
    """|kappa_m| up to the parameter-free prefactor of (19): DC BCOD gain / sqrt(B)."""
    return abs(output_tf5(np.array([0.0]), Oy, Oa, Da, phase=phase, literal=literal, C=C, **kw)[0]) / np.sqrt(B)


def f3dB(f, G):
    g = np.abs(G) / max(np.abs(G[0]), 1e-300)
    below = np.where(g < 1 / np.sqrt(2))[0]
    if below.size == 0:
        return np.inf
    k = below[0]
    # log interpolation
    return float(np.exp(np.interp(np.log(1 / np.sqrt(2)), [np.log(g[k]), np.log(g[k - 1])],
                                  [np.log(f[k]), np.log(f[k - 1])])))


# --------------------------------------------------------------------------- #
# Rabi frequency from laser power (check of Sec. V-A)
# --------------------------------------------------------------------------- #
def rabi_from_power(Pw, diam, mu):
    """Omega = mu E / hbar with E = sqrt(2 I/(c eps0)), I = peak intensity of a Gaussian beam with
    1/e^2 diameter `diam` (I = 2P/(pi w^2)).  Also returns the flat-top value I = P/(pi w^2)."""
    w = diam / 2
    out = {}
    for name, I in [("gauss_peak", 2 * Pw / (np.pi * w ** 2)), ("flat_top", Pw / (np.pi * w ** 2))]:
        E = np.sqrt(2 * I / (P.c * P.eps0))
        out[name] = mu * E / P.hbar
    return out


# --------------------------------------------------------------------------- #
# Lemma 1 / Appendix A: superposition amplitude, exact vs approximation (45)
# --------------------------------------------------------------------------- #
def lemma1_error(ratio, f_rep, f_lp, N=10, span=50e6, cut_mult=6, seed=0):
    """Fig. 5: relative error of approximation (45) w.r.t. the 'accurate expression' sqrt(P_z(t)) of
    (43) (step (a) of App. A already applied: comb-comb and carrier-carrier beats dropped), both
    low-pass filtered at the atomic bandwidth f_lp (ideal).  N carriers at fixed random positions in
    [0, span); comb lines k*f_rep cover the span (B = span/f_rep lines, P_y/B each).
    Only beats |f_x,i - f_y,j| < cut_mult*f_lp are kept (faster beats are removed by the filter).
    ratio = sum_i P_x,i / P_y; P_y = 1."""
    rng = np.random.default_rng(seed)
    Py = 1.0
    Px = ratio * Py / N
    B = max(1, int(round(span / f_rep)))
    fx = np.sort(rng.uniform(0, span, N))
    th = rng.uniform(0, 2 * np.pi, N)
    ph_line = lambda k: 0.0                      # equal MFC phases (Theorem 1 assumption)
    cut = cut_mult * f_lp
    fs = 8 * cut
    n = 2 ** 15
    t = np.arange(n) / fs
    cross = np.zeros(n)
    approx = np.full(n, np.sqrt(Py))
    for i in range(N):
        kn = int(round(fx[i] / f_rep))
        IFn = fx[i] - kn * f_rep
        approx += np.sqrt(Px / B) * np.cos(2 * np.pi * IFn * t + th[i] - ph_line(kn))
        k0, k1 = int(np.floor((fx[i] - cut) / f_rep)), int(np.ceil((fx[i] + cut) / f_rep))
        for k in range(max(k0, 0), min(k1, B) + 1):
            df = fx[i] - k * f_rep
            if abs(df) < cut:
                cross += 2 * np.sqrt(Px * Py / B) * np.cos(2 * np.pi * df * t + th[i] - ph_line(k))
    exact = np.sqrt(np.maximum(Py + N * Px + cross, 0))

    def lp(x):
        X = np.fft.rfft(x)
        X[np.fft.rfftfreq(n, 1 / fs) > f_lp] = 0
        return np.fft.irfft(X, n)
    e, a = lp(exact), lp(approx)
    return float(np.mean(np.abs(e - a)) / np.mean(np.abs(e))), float(np.mean(e)), float(np.mean(a))


# --------------------------------------------------------------------------- #
# Capacity (26)-(28) with a frequency-selective atomic response
# --------------------------------------------------------------------------- #
def capacity(Bs, snr_ref, Bs_ref, gain_of_if, N=10, scheme="contiguous"):
    """R = sum_i (Bs/N) log2(1 + gamma_i),  gamma_i = snr_ref * (Bs_ref/Bs) * g_i.
    snr_ref: per-subcarrier SNR at Bs_ref (noise power proportional to B_i = Bs/N, eq. 20-22).
    g_i    : mean |H(f)|^2/|H(0)|^2 over the IF band occupied by subcarrier i.
    scheme "contiguous": the N data bands occupy [0, Bs] after down-conversion (any IF map that keeps
    the bands disjoint needs an IF span >= Bs; MFC only reorders them)."""
    Bi = Bs / N
    R = 0.0
    for i in range(N):
        g = gain_of_if(i * Bi, (i + 1) * Bi)
        R += Bi * np.log2(1 + snr_ref * (Bs_ref / Bs) * g)
    return R


def band_gain(f, H):
    """Returns g(f1,f2) = mean |H|^2/|H0|^2 on [f1,f2] (interpolated on the grid f)."""
    p = np.abs(H) ** 2 / np.abs(H[0]) ** 2

    def g(f1, f2):
        ff = np.linspace(f1, f2, 64)
        return float(np.mean(np.interp(ff, f, p)))
    return g


# --------------------------------------------------------------------------- #
# Sensing: model (30), MUSIC (33)-(37), FIM / CRB (39)-(41)
# --------------------------------------------------------------------------- #
def steering(theta, M, d_over_lambda=P.d_array_over_lambda, m0=1):
    m = np.arange(m0, m0 + M)
    return np.exp(-1j * 2 * np.pi * d_over_lambda * np.outer(m, np.sin(np.atleast_1d(theta))))


def range_vec(r, N, df, i0=0):
    i = np.arange(i0, i0 + N)
    return np.exp(-1j * 4 * np.pi * df * np.outer(i, np.atleast_1d(r)) / P.c)


def sense_snapshots(targets, M, N, df, J, snr, rng, kappa=1.0):
    """Y[i] (M x J) of (30)/(32): kappa*sum_k alpha_k e^{-j4pi i df r_k/c} a(theta_k) s[n] + w,
    |alpha_k|=1 random phase, s[n] unit-power QPSK (common to all targets), noise var 1/snr."""
    th = np.deg2rad([t for t, _ in targets]); rr = np.array([r for _, r in targets])
    A = steering(th, M)
    alpha = np.exp(1j * rng.uniform(0, 2 * np.pi, len(targets)))
    s = (rng.choice([-1, 1], J) + 1j * rng.choice([-1, 1], J)) / np.sqrt(2)
    C = range_vec(rr, N, df)                                   # N x K
    Y = np.empty((N, M, J), complex)
    for i in range(N):
        Y[i] = kappa * (A @ (alpha * C[i]))[:, None] * s[None, :] \
            + np.sqrt(1 / (2 * snr)) * (rng.standard_normal((M, J)) + 1j * rng.standard_normal((M, J)))
    return Y


def music_peaks(spec, grid, K):
    pk = [k for k in range(1, len(spec) - 1) if spec[k] >= spec[k - 1] and spec[k] >= spec[k + 1]]
    pk = sorted(pk, key=lambda k: -spec[k])[:K]
    return np.sort(grid[pk]) if pk else np.array([])


def music_aoa(Y, K, grid_deg):
    N, M, J = Y.shape
    Yc = Y.transpose(1, 0, 2).reshape(M, N * J)
    R = Yc @ Yc.conj().T / (N * J)
    w, V = np.linalg.eigh(R)
    Un = V[:, : M - K]
    a = steering(np.deg2rad(grid_deg), M)
    spec = 1 / np.sum(np.abs(Un.conj().T @ a) ** 2, axis=0)
    return music_peaks(spec, grid_deg, K), spec


def music_range(Y, theta_hat_deg, df, grid_r, n_sig=1):
    N, M, J = Y.shape
    b = steering(np.deg2rad(theta_hat_deg), M)[:, 0]
    Yk = np.einsum("m,imj->ij", b.conj(), Y) / np.linalg.norm(b)      # N x J  (35)-(36)
    R = Yk @ Yk.conj().T / J
    w, V = np.linalg.eigh(R)
    Un = V[:, : N - n_sig]
    c = range_vec(grid_r, N, df)
    spec = 1 / np.sum(np.abs(Un.conj().T @ c) ** 2, axis=0)
    return grid_r[np.argmax(spec)], spec


def fim_numeric(theta, r, M, N, df, J, snr, kappa=1.0, d_over_lambda=P.d_array_over_lambda,
                i0=1, m0=1, alpha_unknown=False):
    """FIM (39) by direct summation. Parameters [theta, r] (+ Re alpha, Im alpha if unknown).
    snr = |alpha|^2 Ps / sigma^2 (P_{i,k} in (40)); |alpha| = 1, Ps = 1, sigma^2 = 1/snr."""
    m = np.arange(m0, m0 + M)[:, None]
    i = np.arange(i0, i0 + N)[None, :]
    lam = 1.0                                            # d in units of lambda_c
    ph = np.exp(-1j * 2 * np.pi * d_over_lambda * m * np.sin(theta)) * np.exp(-1j * 4 * np.pi * df * i * r / P.c)
    g = kappa * ph                                       # M x N, alpha = 1, s = 1
    dth = g * (-1j * 2 * np.pi * d_over_lambda * m * np.cos(theta))
    dr = g * (-1j * 4 * np.pi * df * i / P.c)
    D = [dth, dr]
    if alpha_unknown:
        D += [g, 1j * g]
    D = [x.ravel() for x in D]
    F = np.array([[np.real(np.vdot(b, a)) for b in D] for a in D]) * 2 * snr * J
    return F


def crb_eq40(theta, M, N, df, J, snr, kappa=1.0, d_over_lambda=P.d_array_over_lambda):
    k2 = np.full(M, abs(kappa) ** 2)
    m = np.arange(1, M + 1)
    S0 = k2.sum(); mu1 = (k2 * m).sum() / S0; mu2 = (k2 * m ** 2).sum() / S0
    lam_c = 1.0; d = d_over_lambda
    crb_th = lam_c ** 2 / (4 * np.pi ** 2 * J * snr * d ** 2 * np.cos(theta) ** 2) \
        * (2 * N + 1) / (N * S0 * ((4 * N + 2) * mu2 - 3 * (N + 1) * mu1 ** 2))
    crb_r = P.c ** 2 / (32 * np.pi ** 2 * J * snr * df ** 2) \
        * mu2 / (N * (N + 1) * S0 * ((2 * N + 1) / 6 * mu2 - (N + 1) / 4 * mu1 ** 2))
    return crb_th, crb_r


def crb_eq41(theta, M, N, df, J, snr, kappa=1.0, d_over_lambda=P.d_array_over_lambda):
    k2 = abs(kappa) ** 2; d = d_over_lambda
    crb_th = 3 / (np.pi ** 2 * J * snr * d ** 2 * np.cos(theta) ** 2) \
        * (2 * N + 1) / (N * M * k2 * (M + 1) * (7 * M * N - M - N - 5))
    crb_r = P.c ** 2 / (4 * np.pi ** 2 * J * snr * df ** 2) \
        * 3 * (2 * M + 1) / (N * (N + 1) * M * k2 * (7 * M * N - M - N - 5))
    return crb_th, crb_r
