"""General ladder model for the 4-/5-/6-level comparison, on ONE ARC-consistent parameter set.

Architectures (levels 0-based in code; |1>..|6> in the docs):
  "4L"  : 6S-6P-47D-48P                 signal + LO on 47D-48P (6.945 GHz)            (Harnessing-type, LO-dressed)
  "5L"  : 6S-6P-47D-48P-48S             AUX on 47D-48P, signal + LO/MFC on 48P-48S     (MC-RAQR)
  "6La" : 6S-6P-47D-48P-48S-48P1/2      as 5L + dressing field on 48S-48P1/2 (34.926 GHz)
  "6Lb" : 6S-6P-47D-48P-48S-48P1/2      AUX on 47D-48P, AUX2 on 48P-48S, signal + LO on 48S-48P1/2
  "5Lc" : 6S-6P-47D-48P-48S             signal + LO on 47D-48P (as 4L) + dressing on 48P-48S
  "6Lc" : 6S-6P-47D-48P-48S-48P1/2      signal + LO on 47D-48P (as 4L) + dressings on 48P-48S and 48S-48P1/2
          (Harnessing signal chain + MC-style auxiliary fields; nesting 6Lc -> 5Lc -> 4L)

Rotating frame: Delta_k = omega_field - |omega_transition| for every step; E_{k+1} = E_k - dir_k Delta_k with
dir = +1 (absorption, upper level above) or -1 (the level below: 47D->48P->48S are downward steps).
This reproduces eq. (6) of MC-RAQR (energies5) exactly.
Decay: |2>->|1> gamma2; every Rydberg level -> |1> with its ARC rate (eq. (9) of MC-RAQR omits them).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import nl
from . import params as P

MHz = P.MHz


@dataclass(frozen=True)
class Arch:
    name: str
    N: int
    dirs: tuple          # direction of each step (N-1)
    roles: tuple         # role of each MW step k >= 2: "aux", "signal", "dress"
    mu: tuple            # dipole of each step (C m); probe/coupling entries unused (Rabi given directly)
    label: str

    @property
    def mw_steps(self):
        return list(range(2, self.N - 1))

    @property
    def signal_step(self):
        return 2 + self.roles.index("signal")

    def controls(self):
        """Names of the free controls (Omega, Delta) of every MW step, in order."""
        out = []
        for k, r in zip(self.mw_steps, self.roles):
            tag = f"{'LO' if r == 'signal' else r}{k + 1}{k + 2}"       # e.g. O_aux34, O_LO45, O_dress56
            out += [f"O_{tag}", f"D_{tag}"]
        return out


MU = (P.mu12, None, P.mu34, P.mu45, P.mu56)
ARCHS = {
    "4L": Arch("4L", 4, (1, 1, -1), ("signal",), MU[:3], "4-level, LO on 47D-48P (Harnessing-type)"),
    "5L": Arch("5L", 5, (1, 1, -1, -1), ("aux", "signal"), MU[:4], "5-level MC-RAQR (AUX 47D-48P, signal 48P-48S)"),
    "6La": Arch("6La", 6, (1, 1, -1, -1, 1), ("aux", "signal", "dress"), MU, "6-level a: MC-RAQR + dressing of 48S"),
    "6Lb": Arch("6Lb", 6, (1, 1, -1, -1, 1), ("aux", "aux", "signal"), MU, "6-level b: two AUX, signal 48S-48P1/2"),
    "5Lc": Arch("5Lc", 5, (1, 1, -1, -1), ("signal", "dress"), MU[:4], "5-level c: 4L signal + dressing 48P-48S"),
    "6Lc": Arch("6Lc", 6, (1, 1, -1, -1, 1), ("signal", "dress", "dress"), MU, "6-level c: 4L signal + 2 dressings"),
}


def operators(arch: Arch, ctrl, Dp=P.Delta_p, Dc=P.Delta_c, Op=P.Omega_p, Oc=P.Omega_c, g2=P.gamma2,
              g_ryd=P.gamma_ryd, ryd_to="ground", g_transit=P.gamma_transit):
    """ctrl = [Omega_2, Delta_2, Omega_3, Delta_3, ...] for the MW steps (rad/s).
    g_transit: repo transit model, C_j = sqrt(g)|1><j| for every j (d rho/dt = g(|1><1| - rho))."""
    ctrl = np.asarray(ctrl, dtype=float)
    rabi = [Op, Oc] + list(ctrl[0::2])
    det = [Dp, Dc] + list(ctrl[1::2])
    E = [0.0]
    for d, D in zip(arch.dirs, det):
        E.append(E[-1] - d * D)
    H = nl.ladder_hamiltonian(rabi, E)
    c = [nl.decay_op(arch.N, 1, 0, g2)]
    g = np.broadcast_to(np.asarray(g_ryd, dtype=float), (4,)) if np.ndim(g_ryd) == 0 else np.asarray(g_ryd)
    for k in range(2, arch.N):
        if g[k - 2] > 0:
            c.append(nl.decay_op(arch.N, k, 0 if ryd_to == "ground" else k - 1, g[k - 2]))
    if g_transit:
        c += [nl.decay_op(arch.N, j, 0, g_transit) for j in range(arch.N)]
    return H, c


def steady(arch, ctrl, **kw):
    H, c = operators(arch, ctrl, **kw)
    L0 = nl.liouvillian(H, c)
    info = nl.steady_state(L0, check=False)
    return info.rho, L0, info


def response(arch, ctrl, f=P.F_GRID, **kw):
    """rho21 and the complex small-signal gains of Re/Im rho21 w.r.t. the SIGNAL Rabi frequency,
    evaluated at f = 0 (first entry) and at the modulation frequencies f (Hz)."""
    rho, L0, info = steady(arch, ctrl, **kw)
    k = arch.signal_step
    W = nl.coupling_operator(arch.N, k, k + 1)
    w = 2 * np.pi * np.concatenate([[0.0], np.atleast_1d(f)])
    Gre = nl.am_gain(L0, rho, W, w, 1, 0, "real")
    Gim = nl.am_gain(L0, rho, W, w, 1, 0, "imag")
    return rho, Gre, Gim, info


C_CHI = -2 * P.N0 * P.mu12 ** 2 / (P.eps0 * P.hbar * P.Omega_p)       # chi = C rho21 (both papers)
KP = 2 * np.pi / P.lambda_p


def readout(rho21, Gre, Gim, mode="bcod", L=P.L):
    """Small-signal read-out gain per rad/s of signal Rabi frequency (array over [0, f...]).

    bcod     : relative probe FIELD change seen by balanced coherent detection with the optical LO phase
               chosen to maximise the DC gain (MC-RAQR (13)-(14) with phi_l optimised); n = 1 + chi/2.
    intensity: relative probe POWER change d(P_out/P_in) (direct detection, Harnessing eq. (2))."""
    chi0 = C_CHI * rho21
    dIm, dRe = C_CHI * np.asarray(Gim), C_CHI * np.asarray(Gre)
    s = 0.5
    if mode == "bcod":
        D = np.arctan2(dRe[0].real, -dIm[0].real)
        return np.exp(-s * KP * L * chi0.imag) * s * KP * L * (-dIm * np.cos(D) + dRe * np.sin(D))
    return -KP * L * dIm * np.exp(-KP * L * chi0.imag)


def metrics(arch, ctrl, f=P.F_GRID, mode="bcod", L=P.L, **kw):
    """kappa_E (|gain| per V/m of signal field at DC), bandwidths and peaking of the normalised response."""
    rho, Gre, Gim, info = response(arch, ctrl, f, **kw)
    H = readout(rho[1, 0], Gre, Gim, mode, L)
    k_om = abs(H[0])
    g = np.abs(H[1:]) / max(k_om, 1e-300)
    gdb = 20 * np.log10(np.maximum(g, 1e-300))
    out_flat = np.where(np.abs(gdb) > 3)[0]
    below = np.where(gdb < -3)[0]
    mu_sig = arch.mu[arch.signal_step]
    return dict(kappa_E=k_om * mu_sig / P.hbar, kappa_Om=k_om, kE_f=np.abs(H[1:]) * mu_sig / P.hbar,
                B_flat=f[out_flat[0]] if out_flat.size else np.inf,
                B_3dB=f[below[0]] if below.size else np.inf,
                peak_dB=float(gdb.max()), transmission=float(np.exp(-0.5 * KP * L * (C_CHI * rho[1, 0]).imag)), ryd_pop=float(np.real(np.trace(rho) - rho[0, 0] - rho[1, 1])),
                degenerate=bool(info.degenerate), H=H)


def sample_controls(arch, n, rng, Om_min=0.1 * MHz, Om_max=P.OMEGA_MW_MAX, D_max=P.DELTA_MW_MAX):
    """Random controls: Rabi log-uniform in [Om_min, Om_max], detuning uniform in [-D_max, D_max]."""
    m = len(arch.mw_steps)
    Om = np.exp(rng.uniform(np.log(Om_min), np.log(Om_max), (n, m)))
    De = rng.uniform(-D_max, D_max, (n, m))
    X = np.empty((n, 2 * m))
    X[:, 0::2], X[:, 1::2] = Om, De
    return X


def pareto(kappa, B):
    """Indices of the Pareto-optimal points (maximise both kappa and B), sorted by B."""
    order = np.argsort(-B)
    best, keep = -np.inf, []
    for i in order:
        if kappa[i] > best:
            keep.append(i)
            best = kappa[i]
    return np.array(keep[::-1])


def capacity(kE_f, B, E, f=P.F_GRID, n=400):
    """Shot-noise-limited Shannon capacity (bit/s) of a flat-PSD signal of amplitude E (V/m) over [0, B]:
    C = int_0^B log2(1 + 4 Phi |kappa_E(f)|^2 E^2 / B) df  (assumptions in the registry, SNR_rule)."""
    fl = np.linspace(B / n, B, n)
    k = np.interp(np.log(fl), np.log(f), np.asarray(kE_f))
    snr = 4 * P.photon_flux * k ** 2 * E ** 2 / B
    return float(np.sum(np.log2(1 + snr)) * (B / n))


def velocity_grid(dv_dense=0.1, v_dense=40.0, dv_coarse=1.5, v_max_sigma=4.0):
    """Non-uniform velocity grid (m/s) and Maxwell-Boltzmann weights (trapezoid).  The narrow features of the
    response (transit 171 kHz, LO ~MHz -> 0.2-2 m/s in kp v) sit at |v| < ~20 m/s; outside, coarse sampling."""
    sigma = np.sqrt(P.kB * P.T / P.m_Cs)
    vm = v_max_sigma * sigma
    vd = np.arange(-v_dense, v_dense + dv_dense / 2, dv_dense)
    vc = np.arange(v_dense + dv_coarse, vm + dv_coarse / 2, dv_coarse)
    v = np.concatenate([-vc[::-1], vd, vc])
    dv = np.gradient(v)
    w = np.exp(-0.5 * (v / sigma) ** 2) * dv
    return v, w / w.sum()


def response_doppler(arch, ctrl, f=P.F_GRID, grid=None, **kw):
    """Thermal (1D Maxwell-Boltzmann) average of rho21 and of the signal gains (linear in rho, so the average of
    the per-class responses is exact).  Counter-propagating probe/coupling: Delta_p -> Delta_p - kp v,
    Delta_c -> Delta_c + kc v (kc = 2 pi / lambda_c).  Microwave Doppler shifts (< 1 kHz) are neglected.
    Not in either paper; used only as a robustness check (OPEN_ISSUES L1)."""
    v, wgt = velocity_grid() if grid is None else grid
    kc = 2 * np.pi / P.lambda_c
    r_avg, Gr_avg, Gi_avg = 0.0, 0.0, 0.0
    Dp0, Dc0 = kw.pop("Dp", P.Delta_p), kw.pop("Dc", P.Delta_c)
    for vi, wi in zip(v, wgt):
        rho, Gr, Gi, _ = response(arch, ctrl, f, Dp=Dp0 - KP * vi, Dc=Dc0 + kc * vi, **kw)
        r_avg = r_avg + wi * rho[1, 0]
        Gr_avg = Gr_avg + wi * Gr
        Gi_avg = Gi_avg + wi * Gi
    return r_avg, Gr_avg, Gi_avg


def kE_f_doppler(arch, ctrl, f=P.F_GRID, L=P.L, grid=None, **kw):
    r, Gr, Gi = response_doppler(arch, ctrl, f, grid=grid, **kw)
    H = readout(r, Gr, Gi, "bcod", L)
    return np.abs(H[1:]) * arch.mu[arch.signal_step] / P.hbar, float(np.exp(-0.5 * KP * L * (C_CHI * r).imag))


# --------------------------------------------------------------------------- #
# Dual-band 6-level ladder (design proposal, feasibility only)
# --------------------------------------------------------------------------- #
DUAL = Arch("6Ld", 6, (1, 1, -1, -1, 1), ("signal", "dress", "dress"), MU,
            "6-level dual band: band A on 47D-48P (6.945 GHz), AUX 48P-48S, band B on 48S-48P1/2 (34.93 GHz)")


def phase_gains(arch, ctrl, steps, mus, f=P.F_GRID, L=P.L, n_phase=16, **kw):
    """kappa_E(f) for small signals on each MW step in `steps` (dipoles `mus`), seen by ONE balanced coherent
    detector whose optical LO phase D is scanned on a grid (common to all steps).
    Returns a list of arrays (n_phase, len(f))."""
    rho, L0, _ = steady(arch, ctrl, **kw)
    w = 2 * np.pi * np.concatenate([[0.0], np.atleast_1d(f)])
    chi0 = C_CHI * rho[1, 0]
    amp = np.exp(-0.5 * KP * L * chi0.imag) * 0.5 * KP * L
    D = np.linspace(0, np.pi, n_phase, endpoint=False)[:, None]
    out = []
    for step, mu in zip(steps, mus):
        W = nl.coupling_operator(arch.N, step, step + 1)
        dRe = C_CHI * nl.am_gain(L0, rho, W, w, 1, 0, "real")
        dIm = C_CHI * nl.am_gain(L0, rho, W, w, 1, 0, "imag")
        out.append(np.abs(amp * (-dIm[None, 1:] * np.cos(D) + dRe[None, 1:] * np.sin(D))) * mu / P.hbar)
    return out


def dual_gains(ctrl, f=P.F_GRID, L=P.L, n_phase=16, **kw):
    """Band A (step 2, mu34) and band B (step 4, mu56) of the dual-band ladder; arrays (n_phase, len(f))."""
    a, b = phase_gains(DUAL, ctrl, (2, 4), (P.mu34, P.mu56), f, L, n_phase, **kw)
    return a, b


def capacity_band(kE_f, f1, f2, E, f=P.F_GRID, n=400):
    """Shot-noise-limited capacity of a flat-PSD signal of amplitude E placed in the IF band [f1, f2]."""
    B = f2 - f1
    fl = np.linspace(f1 + B / n, f2, n)
    k = np.interp(np.log(fl), np.log(f), np.asarray(kE_f))
    return float(np.sum(np.log2(1 + 4 * P.photon_flux * k ** 2 * E ** 2 / B)) * (B / n))
