"""Full noise budget of the 4-/5-/6-level ladder receivers (OPEN_ISSUES L6), on top of ladder6.ser.
Run from <worktree>/python:

    python -m ladder6.noise budget     # noise budget + E_req at the shot-noise SER optima, transfer-function checks
    python -m ladder6.noise check      # 2nd-order distortion model vs the master-equation Monte Carlo of ser.py
    python -m ladder6.noise opt        # re-optimise every architecture for E_req under 3 noise models -> noise_optimum.npy
    python -m ladder6.noise sweep      # laser linewidth 0.1-100 kHz, full noise + distortion, B = 5 MHz -> noise_sweep.npy
    python -m ladder6.noise validate   # RK4 check of every optimum; invalid ones re-optimised with a cap -> noise_valid.npy
    python -m ladder6.noise mc         # master-equation Monte Carlo with the full noise added           -> noise_mc.npy
    python -m ladder6.noise plot       # noise_budget, ereq_noise_models, ser_vs_field_fullnoise, ereq_vs_linewidth

Noise models (each architecture re-optimised per model; target 16-QAM SER 1e-3 after a linear MMSE equaliser):
  shot    registry SNR_rule, linear receiver (= ser.py)
  full    every noise source below, linear receiver
  shot_d  shot noise + second-order (Volterra) distortion of the atoms and of Beer-Lambert, treated as Gaussian noise
  full_d  full noise + distortion (the realistic model)
The distortion model is checked against RK4 at every optimum (validate): where higher orders dominate, the rms signal
Rabi frequency is capped until RK4 confirms the SINR.

Every noise source is a small perturbation of the Lindblad model or of the optical read-out, so each one has its own
transfer function T_x(f) to the BCOD output, computed with the SAME linear response (iw - L0)^-1 as kappa_E(f)
(one eigendecomposition of L0 per operating point).  One-sided output PSD of source x: |T_x(f)|^2 S_x(f).

  shot-type (flat, proportional to shot noise N_sh = 1/(4 Phi), the registry SNR_rule convention):
      x (1 + r_LO + r_el) / eta    detector efficiency, optical-LO intensity noise after CMRR, Johnson + TIA noise
  probe laser   : intensity (RIN/4 on the field amplitude) -> direct term + Omega_p change + 1/Omega_p of chi
                  frequency (S_Delta = 4 pi dnu)            -> detuning Delta_p of the atoms + path-mismatch phase
  coupling laser: intensity -> Omega_c ; frequency -> Delta_c
  every MW step k (LO, AUX, dressing; Rabi Omega_k, dipole mu_k, frequency f_k):
      thermal field (BBR) at f_k, both quadratures, envelope PSD 2 S_E(f_k), S_E = 8 pi f^2 kB T / (3 eps0 c^3)
      source AM and PM noise 2 x 10^(L/10) on Omega_k (in-phase) and on its phase (quadrature)
  atom projection noise: standard-quantum-limit estimate S_E = 2 hbar^2 / (mu^2 N_at T2), field-referred

The signal is unchanged (ser.py): |kappa_E(f)|^2 E^2 / B.  SNR(f) = that / N(f), MMSE post-equaliser SNR as in ser.py.
Atoms at rest, transit variant, 1-cm cell (as ser.py).  All noise parameters are class D in params.py.
"""
from __future__ import annotations

import functools
import os
import sys

import numpy as np

from . import design as D
from . import model as M
from . import nl
from . import params as P
from . import ser as S

MHz = P.MHz
OUT = S.OUT
KW = S.KW
B_MAIN = S.B_MAIN
H_PLANCK = 2 * np.pi * P.hbar
E_CH = 1.602176634e-19
F_STEP = {2: P.f34, 3: P.f45, 4: P.f56}
LW_SWEEP = (1e2, 1e3, 1e4, 1e5)

# source groups (keys of terms()) used in tables and figures
GROUPS = {
    "shot": ("shot",),
    "detector (eta, electronics, LO RIN)": ("detector",),
    "BBR, signal step": ("bbr_sig",),
    "BBR, other MW steps": ("bbr_aux",),
    "MW sources AM/PM": ("mw_src",),
    "laser frequency": ("nu_p", "nu_c"),
    "laser intensity": ("rin_p", "rin_c"),
    "atom projection (SQL est.)": ("qpn",),
}


# ------------------------------------------------------------------ constants of the read-out chain
def shot_factor():
    """(1 + r_LO + r_el)/eta: factor on the ideal shot noise of the balanced detector."""
    nu = P.c / P.lambda_p
    phi_lo = P.P_LO_opt / (H_PLANCK * nu)
    i_lo = P.eta_pd * E_CH * phi_lo
    shot = 2 * E_CH * i_lo                                                        # A^2/Hz, one-sided
    el = 4 * P.kB * P.T / P.PD_Rs + P.TIA_in ** 2 + P.TIA_vn ** 2 / (P.PD_Rs + P.TIA_Zin) ** 2
    r_el = el / shot
    r_lo = P.eta_pd * phi_lo * 10 ** (P.RIN_dB / 10) * 10 ** (-P.CMRR_dB / 10) / 2
    return (1 + r_lo + r_el) / P.eta_pd, dict(r_el=r_el, r_LO=r_lo, eta=P.eta_pd)


def S_bbr(f, T=None):
    """One-sided PSD (V/m)^2/Hz of ONE spherical component of the isotropic thermal field at f (Rayleigh-Jeans)."""
    T = P.T_BBR if T is None else T
    return 8 * np.pi * f ** 2 * P.kB * T / (3 * P.eps0 * P.c ** 3)


def S_qpn(mu, L=None):
    L = KW["L"] if L is None else L
    n_at = P.N0 * np.pi * P.w_beam ** 2 * L
    return 2 * P.hbar ** 2 / (mu ** 2 * n_at) * P.gamma_transit


# ------------------------------------------------------------------ transfer functions
class Point:
    """One operating point: steady state, eigendecomposition of L0 and the BCOD read-out (optical LO phase fixed by
    the signal at DC, exactly as model.readout)."""

    def __init__(self, name, x, f, **kw):
        self.arch = arch = M.ARCHS[name]
        self.x = np.asarray(x, dtype=float)
        self.f = np.atleast_1d(np.asarray(f, dtype=float))
        H, c = M.operators(arch, self.x, g_transit=KW["g_transit"], **kw)
        L0 = nl.liouvillian(H, c)
        self.rho = nl.steady_state(L0, check=False).rho
        lam, V = np.linalg.eig(L0)
        self.Vi, self.V1 = np.linalg.inv(V), V[1]
        self.keep = np.abs(lam) > 1e-3 * P.gamma_ryd[1]
        self.lam = lam[self.keep]
        self.om = 2 * np.pi * np.concatenate([[0.0], self.f])[:, None]
        self.chi0 = M.C_CHI * self.rho[1, 0]
        self.q = 0.5 * M.KP * KW["L"]
        self.t = np.exp(-self.q * self.chi0.imag)
        Gr, Gi = self.gains(self.Wx(arch.signal_step))
        self.Dph = np.arctan2(M.C_CHI * Gr[0].real, -M.C_CHI * Gi[0].real)
        self.mu_sig = arch.mu[arch.signal_step]

    # perturbation operators (dH/da for a real perturbation a)
    def Wx(self, k):
        return nl.coupling_operator(self.arch.N, k, k + 1)

    def Wy(self, k):
        N = self.arch.N
        return 0.5j * (nl.ket_bra(N, k + 1, k) - nl.ket_bra(N, k, k + 1))

    def Wdet(self, k):
        d = np.zeros(self.arch.N)
        d[k + 1:] = -self.arch.dirs[k]
        return np.diag(d).astype(complex)

    def gains(self, W):
        src = nl.commutator_superop(W) @ nl.vec(self.rho)
        w = (self.V1 * (self.Vi @ src))[self.keep]
        Xp = (w / (1j * self.om - self.lam)).sum(1)
        Xm = (w / (-1j * self.om - self.lam)).sum(1)
        return (Xp + Xm.conj()) / 2, (Xp - Xm.conj()) / 2j

    def T(self, W):
        """Read-out transfer per unit perturbation, at [0, f...] (relative probe-field units, as model.readout)."""
        Gr, Gi = self.gains(W)
        c, s = np.cos(self.Dph), np.sin(self.Dph)
        return self.t * self.q * M.C_CHI * (-Gi * c + Gr * s)

    def kappa(self):
        return np.abs(self.T(self.Wx(self.arch.signal_step))[1:]) * self.mu_sig / P.hbar

    def terms(self, linewidth=None):
        """One-sided output PSDs (relative probe-field units^2 / Hz) of every source at the frequencies f."""
        lw = P.linewidth if linewidth is None else linewidth
        arch, x = self.arch, self.x
        n = self.f.size
        c, s = np.cos(self.Dph), np.sin(self.Dph)
        sh = 1 / (4 * P.photon_flux)
        out = dict(shot=np.full(n, sh), detector=np.full(n, sh * (shot_factor()[0] - 1)))
        rin = 10 ** (P.RIN_dB / 10) / 4                       # relative field-amplitude PSD
        # probe intensity: direct amplitude + atoms (Omega_p) + chi = C rho with C ~ 1/Omega_p
        Ta = (self.t * c + self.T(self.Wx(0)) * P.Omega_p
              + self.t * self.q * (self.chi0.imag * c - self.chi0.real * s))[1:]
        out["rin_p"] = np.abs(Ta) ** 2 * rin
        out["rin_c"] = np.abs(self.T(self.Wx(1))[1:] * P.Omega_c) ** 2 * rin
        S_nu = 4 * np.pi * lw                                 # (rad/s)^2/Hz of the instantaneous detuning
        w = 2 * np.pi * self.f
        tau = P.dL_path / P.c
        path = self.t * s * (1 - np.exp(-1j * w * tau)) / (1j * w)
        out["nu_p"] = np.abs(self.T(self.Wdet(0))[1:] + path) ** 2 * S_nu
        out["nu_c"] = np.abs(self.T(self.Wdet(1))[1:]) ** 2 * S_nu
        L_mw = 2 * 10 ** (P.L_MW_dBc / 10)
        bs, ba, ms = np.zeros(n), np.zeros(n), np.zeros(n)
        for j, k in enumerate(arch.mw_steps):
            Tx, Ty = self.T(self.Wx(k))[1:], self.T(self.Wy(k))[1:]
            p2 = np.abs(Tx) ** 2 + np.abs(Ty) ** 2
            bbr = p2 * (arch.mu[k] / P.hbar) ** 2 * 2 * S_bbr(F_STEP[k])
            if k == arch.signal_step:
                bs = bs + bbr
            else:
                ba = ba + bbr
            ms = ms + p2 * x[2 * j] ** 2 * L_mw
        out.update(bbr_sig=bs, bbr_aux=ba, mw_src=ms)
        out["qpn"] = self.kappa() ** 2 * S_qpn(self.mu_sig)
        return out


def distortion(p, B, n=40, full=False):
    """Second-order (Volterra) distortion of the read-out for a Gaussian signal with flat PSD over [0, B].

    v(t) = sum_{w in +/-w_k} V(w) e^{iwt}, w_k = 2 pi k B/n.  rho1(w) = R(w) A x0, rho2(w1, w2) = R(w1+w2) A R(w1) A x0
    (R = (iw - L0)^-1, A = -i[W, .]); output y = t Re(e^{-iD}(e^{iq dchi} - 1)) to second order, including the
    Beer-Lambert term -q^2 dchi^2 / 2.  Returns (f_k, Dr) with Dr(f) = <|Y2(f)|^2> / <|Y1(f)|^2> at E = 1 V/m rms;
    it scales as E^2, so the distortion-limited per-bin SNR is 1 / (Dr E^2)."""
    k = p.arch.signal_step
    A = nl.commutator_superop(p.Wx(k))
    x0 = nl.vec(p.rho)
    Vfull = np.linalg.inv(p.Vi)
    lam, keep = p.lam, p.keep
    wk = 2 * np.pi * np.arange(1, n + 1) * B / n
    w = np.concatenate([-wk[::-1], wk])                                   # signed tones
    Vk, Vik = Vfull[:, keep], p.Vi[keep]
    s1 = Vik @ (A @ x0)                                                    # modal source of first order
    X1 = Vk @ (s1[:, None] / (1j * w[None] - lam[:, None]))                # (N^2, 2n) first-order states
    r1 = X1[1]
    U = Vik @ (A @ X1)                                                     # modal source of second order, per w1
    W1, W2 = np.meshgrid(w, w, indexing="ij")
    ws = W1 + W2
    r2 = np.einsum("j,jab->ab", p.V1[keep], U[:, :, None] / (1j * ws[None] - lam[:, None, None]))
    qC = p.q * M.C_CHI
    z = 1j * qC * r2 - 0.5 * qC ** 2 * r1[:, None] * r1[None, :]
    e = np.exp(-1j * p.Dph)
    h2 = 0.5 * p.t * (e * z + np.conj(e * z[::-1, ::-1]))                  # coefficient of V(w1) V(w2) e^{i(w1+w2)t}
    h1 = 0.5 * p.t * (e * 1j * qC * r1 + np.conj(e * 1j * qC * r1[::-1]))
    sig = p.mu_sig / P.hbar                                                # signal Rabi per V/m
    Pt = sig ** 2 / (2 * n)                                                # <|V(w)|^2> per signed tone at E = 1 V/m
    a, b = np.triu_indices(2 * n)                                          # unordered pairs (a <= b)
    m = np.rint((w[a] + w[b]) / wk[0]).astype(int)
    pw = np.where(a == b, 2 * np.abs(h2[a, b]) ** 2, np.abs(h2[a, b] + h2[b, a]) ** 2) * Pt ** 2   # Gaussian moments
    ok = (m >= 1) & (m <= n)
    Y2 = np.bincount(m[ok] - 1, weights=pw[ok], minlength=n)
    Y1 = np.abs(h1[n:]) ** 2 * Pt
    if full:
        return wk / (2 * np.pi), Y2, Y1
    return wk / (2 * np.pi), Y2 / Y1


def noise_total(terms):
    return sum(terms.values())


def snr_mmse(kf, N, B, E):
    g = kf ** 2 / (B * N)
    E = np.atleast_1d(E)
    return 1 / np.mean(1 / (1 + g[None] * E[:, None] ** 2), axis=1) - 1


def E_req(kf, N, B, target=S.SNR_T):
    g = kf ** 2 / (B * N)
    lo, hi = -9.0, 6.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if 1 / np.mean(1 / (1 + g * 10 ** (2 * mid))) - 1 < target:
            lo = mid
        else:
            hi = mid
    return 10 ** hi


def evaluate(name, x, B, linewidth=None):
    p = Point(name, x, S._grid(B))
    tm = p.terms(linewidth)
    return p.kappa(), tm


def snr_bins(kf, Nn, Dr, B, E):
    """Per-bin SINR (rows: E): noise SNR kappa^2 E^2/(B N) and second-order distortion 1/(Dr E^2), as Gaussian noise."""
    E = np.atleast_1d(E)[:, None]
    return 1 / (B * Nn[None] / (kf[None] ** 2 * E ** 2) + Dr[None] * E ** 2)


def sinr_post(kf, Nn, Dr, B, E):
    return 1 / np.mean(1 / (1 + snr_bins(kf, Nn, Dr, B, E)), axis=1) - 1


def E_req_d(kf, Nn, Dr, B, target=S.SNR_T, E_max=10.0):
    """Smallest rms field (<= E_max) reaching the post-MMSE SINR target, or (None, best SINR) if unreachable."""
    lg = np.linspace(-7, np.log10(E_max), 161)
    s = sinr_post(kf, Nn, Dr, B, 10 ** lg)
    j = int(np.argmax(s))
    if s[j] < target:
        return None, float(s[j])
    lo, hi = lg[0], lg[j]
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if sinr_post(kf, Nn, Dr, B, 10 ** mid)[0] < target:
            lo = mid
        else:
            hi = mid
    return 10 ** hi, float(s[j])


def model_terms(name, x, B, mode, linewidth=None):
    """kappa_E, total noise N(f) and distortion ratio Dr(f) on the ser._grid(B) frequencies.
    mode: 'shot' (registry SNR_rule, linear), 'shot_d' (+ distortion), 'full' (full noise, linear), 'full_d'."""
    p = Point(name, x, S._grid(B))
    kf = p.kappa()
    Nn = noise_total(p.terms(linewidth)) if mode.startswith("full") else np.full(kf.size, 1 / (4 * P.photon_flux))
    if mode.endswith("_d"):
        f, Dr = distortion(p, B)
        Dr = np.interp(S._grid(B), f, Dr)
    else:
        Dr = np.zeros(kf.size)
    return kf, Nn, Dr


def E_cap(name, cap):
    """rms field whose signal Rabi frequency is cap (rad/s); None -> no cap."""
    a = M.ARCHS[name]
    return 10.0 if cap is None else cap * P.hbar / a.mu[a.signal_step]


def cost(name, x, B, mode="full_d", linewidth=None, cap=None):
    """dB(mV/m) of E_req; if the SINR target is unreachable: 100 + 10 x shortfall (dB), so Nelder-Mead can move.
    cap: upper bound (rad/s) of the rms signal Rabi frequency (validity of the 2nd-order model, see validate)."""
    try:
        kf, Nn, Dr = model_terms(name, x, B, mode, linewidth)
    except np.linalg.LinAlgError:
        return 1e3
    E, s = E_req_d(kf, Nn, Dr, B, E_max=E_cap(name, cap))
    if E is None:
        return 100 + 10 * (10 * np.log10(S.SNR_T) - 10 * np.log10(max(s, 1e-30)))
    return 20 * np.log10(E / 1e-3)


def cost_full(name, x, B, linewidth=None):
    return cost(name, x, B, "full", linewidth)


def input_referred(kf, tm):
    """Band average of each group, referred to the signal field: <N_x(f) / |kappa_E(f)|^2>, (V/m)^2/Hz."""
    return {g: float(np.mean(sum(tm[k] for k in ks) / kf ** 2)) for g, ks in GROUPS.items()}


def check_fd(o, eps=1e-3):
    """DC gains of rho21 for every new perturbation operator vs a central finite difference of the steady state
    (H -> H +/- eps W, eps in rad/s relative to the 1-MHz scale)."""
    worst = 0.0
    for k, (c, x) in o[B_MAIN].items():
        p = Point(k, x, [1e3])
        H0, cops = M.operators(p.arch, x, g_transit=KW["g_transit"])
        Ws = [p.Wdet(0), p.Wdet(1), p.Wx(0), p.Wx(1)] + [W(j) for j in p.arch.mw_steps for W in (p.Wx, p.Wy)]
        for W in Ws:
            h = eps * MHz
            r = [nl.steady_state(nl.liouvillian(H0 + s * h * W, cops), check=False).rho[1, 0] for s in (1, -1)]
            fd = (r[0] - r[1]) / (2 * h)
            Gr, Gi = p.gains(W)
            an = Gr[0].real + 1j * Gi[0].real
            worst = max(worst, abs(an - fd) / max(abs(fd), abs(an), 1e-12))   # quadrature: DC gain = 0 (gauge)
    D.line("DC gains of laser-detuning / Omega_p,c / MW in-phase + quadrature operators vs finite difference, 6 optima "
           "(quadrature gains vanish at DC: one phase per ladder step is a gauge)",
           "same", f"max rel. diff {worst:.1e}", "MATCH" if worst < 1e-4 else "MISMATCH")


# ------------------------------------------------------------------ budget at the shot-noise optima
def budget():
    o = S._opt()
    fac, r = shot_factor()
    print("\n== read-out chain ==")
    print(f"  eta {r['eta']}, r_el (Johnson + TIA vs LO shot) {r['r_el']:.3f}, r_LO (LO RIN after CMRR) {r['r_LO']:.3f}"
          f" -> shot noise x {fac:.3f} ({10 * np.log10(fac):+.2f} dB)")
    print("  BBR one-component field PSD: " + ", ".join(f"{f / 1e9:.3f} GHz {S_bbr(f):.2e}" for f in F_STEP.values()) + " (V/m)^2/Hz")
    print("  QPN (SQL estimate) field PSD: " + ", ".join(f"mu{k + 1}{k + 2} {S_qpn(M.MU[k]):.1e}" for k in (2, 3, 4)) + " (V/m)^2/Hz")
    # consistency: same kappa as ser.kE_fast, and shot-only E_req reproduced
    d = max(np.max(np.abs(Point(k, x, S._grid(B)).kappa() / S.kE_fast(k, x, S._grid(B)) - 1))
            for B in S.BS for k, (c, x) in o[B].items())
    D.line("kappa_E of noise.Point vs ser.kE_fast at the 18 SER optima", "same", f"max rel. diff {d:.1e}", "MATCH" if d < 1e-8 else "MISMATCH")
    check_fd(o)
    print(f"\n== rms field for 16-QAM SER = 1e-3 at the SHOT-NOISE optima (not re-optimised); dB relative to shot only ==")
    for B in S.BS:
        print(f"  B = {B / 1e6:g} MHz")
        for k in M.ARCHS:
            c, x = o[B][k]
            kf, tm = evaluate(k, x, B)
            e_sh, e_full = 10 ** (c / 20), E_req(kf, noise_total(tm), B) * 1e3
            ir = input_referred(kf, tm)
            tot = sum(ir.values())
            top = sorted(ir.items(), key=lambda t: -t[1])[:3]
            print(f"    {k:4s} shot {e_sh:8.3f} | full {e_full:8.3f} mV/m ({20 * np.log10(e_full / e_sh):+6.2f} dB) | "
                  + ", ".join(f"{g} {100 * v / tot:.0f}%" for g, v in top))


# ------------------------------------------------------------------ re-optimisation
MODES = {"shot": "shot noise, linear (ser.py)", "full": "full noise, linear",
         "shot_d": "shot noise + 2nd-order distortion", "full_d": "full noise + 2nd-order distortion"}


def _opt_B(B, par, fn, seeds=(), maxfev=500):
    """As ser._opt_B, with cost fn; starts: screen points ranked by fn, shot / capacity optima, seeds (dicts arch -> (c, x))."""
    res = D._load("transit")
    sh = S._opt().get(B)
    old = np.load(os.path.join(OUT, "optimum_transit.npy"), allow_pickle=True).item().get(B)
    parent = {c: p for p, c in D.NEST.items()}
    cur = {}
    for rnd in range(3):
        jobs = []
        for k, arch in M.ARCHS.items():
            if rnd == 0:
                c0 = np.array([fn(k, x, B) for x in res[k]["X"][:300]])
                starts = list(res[k]["X"][np.argsort(c0)[:3]])
                starts += [v[k][1] for v in (sh, old, *seeds) if v is not None]
            else:
                starts = [cur[k][1]]
                if k in parent:
                    starts += [np.concatenate([cur[parent[k]][1], [w * MHz, 0.0]]) for w in (0.1, 1e-4)]
                if k in D.NEST:
                    starts.append(cur[D.NEST[k]][1][:2 * len(arch.mw_steps)])
            jobs += [(k, B, [x], maxfev, fn) for x in starts]
        for j, c in zip(jobs, par(S._nm, jobs)):
            if j[0] not in cur or c[0] < cur[j[0]][0]:
                cur[j[0]] = c
    for _ in range(2):                                 # final pass: parent at the child's optimum
        for pa, ch in D.NEST.items():
            x = cur[ch][1][:2 * len(M.ARCHS[pa].mw_steps)]
            c = fn(pa, x, B)
            if c < cur[pa][0]:
                cur[pa] = (c, x)
    return cur


def _nopt():
    return np.load(os.path.join(OUT, "noise_optimum.npy"), allow_pickle=True).item()


def opt(modes=("full", "shot_d", "full_d")):
    path = os.path.join(OUT, "noise_optimum.npy")
    o = _nopt() if os.path.exists(path) else {}
    with S.Pool() as par:
        for mode in modes:
            fn = functools.partial(cost, mode=mode)
            seeds = [o[m] for m in o if m != mode]
            o[mode] = {B: _opt_B(B, par, fn, [s[B] for s in seeds]) for B in S.BS}
            np.save(path, o, allow_pickle=True)
            print(f"  {mode} done", flush=True)
    _table(o)


def _table(o):
    sh = {"shot": S._opt(), **o}
    print(f"\n== rms field (mV/m) for 16-QAM SER = 1e-3 (post SINR {10 * np.log10(S.SNR_T):.2f} dB), each model re-optimised; "
          f"(dB vs 4L); '-' = target unreachable ==")
    for B in S.BS:
        print(f"  B = {B / 1e6:g} MHz " + "".join(f"| {MODES[m][:34]:>34s} " for m in MODES))
        for k in M.ARCHS:
            row = []
            for m in MODES:
                c, c4 = sh[m][B][k][0], sh[m][B]["4L"][0]
                row.append((f"{10 ** (c / 20):10.3f} ({c - c4:+6.2f} dB)" if c4 < 99 else f"{10 ** (c / 20):10.3f} (4L: -)") if c < 99 else f"{'-':>10s} (SINR max {10 * np.log10(S.SNR_T) - (c - 100) / 10:5.1f} dB)")
            print(f"    {k:4s}   " + "".join(f"| {r:>34s} " for r in row))
        print("    controls at the full_d optimum: " + "; ".join(
            f"{k}: " + " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(M.ARCHS[k].controls(), o["full_d"][B][k][1])) for k in M.ARCHS))
        print("    top noise at the full_d optimum: " + "; ".join(
            f"{k}: {_top(k, o['full_d'][B][k][1], B)}" for k in M.ARCHS))


def _top(k, x, B):
    kf, tm = evaluate(k, x, B)
    ir = input_referred(kf, tm)
    tot = sum(ir.values())
    g, v = max(ir.items(), key=lambda t: t[1])
    return f"{g} {100 * v / tot:.0f}%"


def sweep():
    o = _nopt()
    r = {}
    with S.Pool() as par:
        for lw in LW_SWEEP:
            fn = functools.partial(cost, mode="full_d", linewidth=lw)
            r[lw] = _opt_B(B_MAIN, par, fn, [o["full_d"][B_MAIN], o["shot_d"][B_MAIN]], maxfev=300)
            print(f"  linewidth {lw / 1e3:g} kHz: " + ", ".join(f"{k} {10 ** (r[lw][k][0] / 20):.3f}" for k in M.ARCHS) + " mV/m", flush=True)
    np.save(os.path.join(OUT, "noise_sweep.npy"), r, allow_pickle=True)


# ------------------------------------------------------------------ Monte Carlo with the full noise
def _mc_job(name, x, B, off, nrep=100, mods=(4, 16)):
    kf, Nn, Dr = model_terms(name, x, B, "full_d")
    Es = []
    for m in mods:
        E0, _ = E_req_d(kf, Nn, Dr, B, S.snr_for_ser(m, 1e-3))
        if E0 is None:                                  # unreachable: centre on the SINR maximum
            lg = np.linspace(-7, 1, 161)
            E0 = 10 ** lg[np.argmax(sinr_post(kf, Nn, Dr, B, 10 ** lg))]
        Es.append(E0 * 10 ** (np.asarray(off) / 20))
    Es = np.concatenate(Es)
    ms = [m for m in mods for _ in off]
    snr = sinr_post(kf, Nn, Dr, B, Es)
    snr_lin = sinr_post(kf, Nn, 0 * Dr, B, Es)
    H, fr = S.run_frames(name, x, B, ms, Es)
    nsym = H.size
    pt = Point(name, x, np.arange(1, nsym + 1) * B / nsym)
    Nt = noise_total(pt.terms())
    rng = np.random.default_rng(5)
    r = {}
    for j, m in enumerate(ms):
        i, YL, Y = fr[j]
        g = Es[j] ** 2 / (B * Nt)                      # per-bin SNR = |H|^2 g, coloured noise
        row = (Es[j], snr[j], snr_lin[j], *S._detect(YL, H, g, i, m, rng, nrep), *S._detect(Y, H, g, i, m, rng, nrep), S._dist(YL, Y))
        r.setdefault(m, []).append(row)
    return {(name, B, m): dict(zip(("E", "snr", "snr_lin", "lin_ser", "lin_ber", "ser", "ber", "dist"), np.array(v).T))
            for m, v in r.items()}


def mc(n_off=7):
    o = _nopt()["full_d"]
    ks = list(M.ARCHS)
    r = {}
    with S.Pool() as par:
        for q in par(_mc_job, [(k, o[B_MAIN][k][1], B_MAIN, np.linspace(-6, 3, n_off)) for k in ks]):
            r.update(q)
    np.save(os.path.join(OUT, "noise_mc.npy"), r, allow_pickle=True)
    print(f"\n== B = {B_MAIN / 1e6:g} MHz, full noise, full_d optima: SER formula (noise only) / formula (noise + distortion) / "
          f"linear-channel MC / master-equation MC ==")
    for (k, B, m), d in r.items():
        for j in range(len(d["E"])):
            print(f"  {k:4s} {m:2d}-QAM E {d['E'][j] * 1e3:8.3f} mV/m SINR {10 * np.log10(d['snr'][j]):5.1f} dB | "
                  f"SER {S.ser_qam(m, d['snr_lin'][j]):.1e} / {S.ser_qam(m, d['snr'][j]):.1e} / {d['lin_ser'][j]:.1e} / {d['ser'][j]:.1e}"
                  f" | distortion {d['dist'][j]:.1e}")


def check_distortion():
    """Volterra distortion vs the master-equation Monte Carlo of ser.py (shot-noise optima, B = 5 MHz) and the SER it predicts."""
    old = np.load(os.path.join(OUT, "ser_mc.npy"), allow_pickle=True).item()
    o = S._opt()[B_MAIN]
    worst_d, worst_s = 0.0, 0.0
    for k in M.ARCHS:
        d = old[(k, B_MAIN, 16)]
        p = Point(k, o[k][1], [1e3])
        f, Y2, Y1 = distortion(p, B_MAIN, full=True)
        kf, Nn, Dr = model_terms(k, o[k][1], B_MAIN, "shot_d")
        for j in range(len(d["E"])):
            dv = np.sqrt(Y2.sum() / Y1.sum()) * d["E"][j]
            worst_d = max(worst_d, abs(np.log(dv / d["dist"][j])))
            if d["ser"][j] > 3e-3:
                sp = S.ser_qam(16, sinr_post(kf, Nn, Dr, B_MAIN, d["E"][j])[0])
                worst_s = max(worst_s, abs(np.log10(sp / d["ser"][j])))
    D.line("2nd-order Volterra distortion vs master-equation MC (rms, 6 archs x 8 fields, B = 5 MHz)", "same",
           f"max ratio {np.exp(worst_d):.2f}", "MATCH" if np.exp(worst_d) < 1.3 else "MISMATCH")
    D.line("16-QAM SER from SINR (noise + distortion as Gaussian) vs master-equation MC, SER > 3e-3", "same",
           f"max factor {10 ** worst_s:.2f}", "MATCH" if 10 ** worst_s < 2 else "MISMATCH")


# ------------------------------------------------------------------ RK4 validation of every reported optimum


def rk4_check(name, x, B, mode="full_d", linewidth=None, cap=None):
    """At E_req (16-QAM SER 1e-3) of the operating point x: (E_req, model distortion, RK4 distortion, post-MMSE SINR in dB
    with the distortion rescaled to the RK4 value).  The point is valid if that SINR still meets the target (-0.5 dB)."""
    kf, Nn, Dr = model_terms(name, x, B, mode, linewidth)
    E, _ = E_req_d(kf, Nn, Dr, B, E_max=E_cap(name, cap))
    if E is None:
        return None, np.nan, np.nan, np.nan
    f, Y2, Y1 = distortion(Point(name, x, [1e3]), B, full=True)
    dm = float(np.sqrt(Y2.sum() / Y1.sum()) * E)
    _, fr = S.run_frames(name, x, B, [16], [E], nfr=2)
    dr = S._dist(fr[0][1], fr[0][2])
    Dr_rk = Dr * (dr / dm) ** 2 if dm > 1e-6 else np.full(Dr.size, dr ** 2 / E ** 2)
    return E, dm, dr, float(10 * np.log10(sinr_post(kf, Nn, np.maximum(Dr, Dr_rk), B, E)[0]))


def _ok(E, dm, dr, sinr_db):
    return E is None or sinr_db >= 10 * np.log10(S.SNR_T) - 0.5


def _recap(name, B, mode, linewidth, starts, E_bad, par, maxfev=400):
    """Re-optimise with a decreasing cap on the rms signal Rabi frequency until RK4 confirms the 2nd-order model."""
    a = M.ARCHS[name]
    cap = E_bad * a.mu[a.signal_step] / P.hbar
    for _ in range(8):
        cap *= 0.6
        fn = functools.partial(cost, mode=mode, linewidth=linewidth, cap=cap)
        best = min(par(S._nm, [(name, B, [x], maxfev, fn) for x in starts]), key=lambda t: t[0])
        if best[0] >= 99:
            print(f"      cap {cap / MHz:.3g} MHz rms: target unreachable (SINR max {10 * np.log10(S.SNR_T) - (best[0] - 100) / 10:.1f} dB)", flush=True)
            return best, cap, (None, np.nan, np.nan, np.nan)
        chk = rk4_check(name, best[1], B, mode, linewidth, cap)
        print(f"      cap {cap / MHz:.3g} MHz rms: E_req {10 ** (best[0] / 20):.3f} mV/m, distortion model {chk[1]:.3f} / RK4 {chk[2]:.3f}, "
              f"SINR with RK4 distortion {chk[3]:.1f} dB", flush=True)
        if _ok(*chk):
            return best, cap, chk
        starts = [best[1]] + list(starts)
    return best, cap, chk


def validate():
    """RK4 check of every optimum of the distortion-aware models and of the linewidth sweep; invalid ones are
    re-optimised with a signal-Rabi cap (_recap).  Writes the corrected optima back and noise_valid.npy."""
    o, sw = _nopt(), np.load(os.path.join(OUT, "noise_sweep.npy"), allow_pickle=True).item()
    rep = {}
    jobs = [(m, B, None) for m in ("shot_d", "full_d") for B in S.BS] + [("full_d", B_MAIN, lw) for lw in sw]
    with S.Pool() as par:
        for mode, B, lw in jobs:
            tab = o[mode][B] if lw is None else sw[lw]
            ks = list(M.ARCHS)
            chks = par(rk4_check, [(k, tab[k][1], B, mode, lw) for k in ks])
            for k, chk in zip(ks, chks):
                tag = f"{mode} B={B / 1e6:g} MHz" + ("" if lw is None else f" lw={lw / 1e3:g} kHz")
                ok = _ok(*chk)
                print(f"  {tag:30s} {k:4s} E_req {('-' if chk[0] is None else f'{chk[0] * 1e3:.3f}'):>9s} mV/m  distortion model "
                      f"{chk[1]:.3f} / RK4 {chk[2]:.3f}, SINR with RK4 distortion {chk[3]:5.1f} dB  {'OK' if ok else 'INVALID -> re-optimise with a cap'}", flush=True)
                cap = None
                if not ok:
                    starts = [tab[k][1]] + [o[m][B][k][1] for m in o if B in o[m]]
                    best, cap, chk = _recap(k, B, mode, lw, starts, chk[0], par)
                    tab[k] = best
                rep[(mode, B, lw, k)] = dict(E=chk[0], d_model=chk[1], d_rk4=chk[2], sinr_rk4_dB=chk[3], cap=cap, ok=_ok(*chk))
    np.save(os.path.join(OUT, "noise_optimum.npy"), o, allow_pickle=True)
    np.save(os.path.join(OUT, "noise_sweep.npy"), sw, allow_pickle=True)
    np.save(os.path.join(OUT, "noise_valid.npy"), rep, allow_pickle=True)
    _table(o)
    print("\n== linewidth sweep (full noise + distortion, B = 5 MHz, RK4-validated), E_req mV/m ==")
    for lw in sorted(sw):
        print(f"  {lw / 1e3:6g} kHz: " + ", ".join(f"{k} {10 ** (sw[lw][k][0] / 20):.3f}" if sw[lw][k][0] < 99 else f"{k} -" for k in M.ARCHS))


PARTS = dict(budget=budget, check=check_distortion, opt=opt, sweep=sweep, validate=validate, mc=mc)

if __name__ == "__main__":
    for s in (sys.argv[1:] or list(PARTS)):
        if s == "plot":
            from .noise_plot import plot
            plot()
        else:
            PARTS[s]()
