"""SER / BER of the 4-/5-/6-level ladder receivers versus SNR and versus signal field.
Run from <worktree>/python:

    python -m ladder6.ser opt       # operating points optimised for the SER metric -> results/ladder6/ser_optimum.npy
    python -m ladder6.ser mc        # linear-channel and full master-equation Monte Carlo -> ser_mc.npy
    python -m ladder6.ser doppler   # same operating points with the thermal average -> ser_doppler.npy
    python -m ladder6.ser plot      # tables + ser_vs_snr.png, ser_vs_field.png

Signal: uncoded Gray square M-QAM, symbol rate = B, occupying the IF band [0, B] (carrier B/2) as a real amplitude
modulation of the signal Rabi frequency; E = rms signal field.  Noise: shot noise, registry SNR_rule,
snr(f) = 4 Phi |kappa_E(f)|^2 E^2 / B.  Receiver: single carrier + linear MMSE equaliser (channel known), whose
post-equaliser SNR is 1/<1/(1+snr(f))> - 1.  Variant: transit relaxation, 1-cm cell (the physical variant).

Because SER(SNR_post) is a property of the constellation alone, architectures are ranked by E_req, the field needed
for a target SNR_post, and each architecture is optimised for E_req with the same nesting rules as design.refine.
"""
from __future__ import annotations

import os
import sys

import numpy as np
from scipy.special import erfc

from . import design as D
from . import model as M
from . import nl
from . import params as P

MHz = P.MHz
OUT = D.OUT
KW = D.VARIANTS["transit"]
BS = D.B_OPT
B_MAIN = 5e6
NF = 400
NJ = max(1, min(6, (os.cpu_count() or 2) // 2 - 1))      # worker processes; leaves cores free


class Pool:
    """Minimal ordered process pool (joblib is not a dependency here)."""
    def __enter__(self):
        from concurrent.futures import ProcessPoolExecutor
        self.ex = ProcessPoolExecutor(NJ)
        return self

    def __exit__(self, *a):
        self.ex.shutdown()

    def __call__(self, fn, jobs):
        fut = [self.ex.submit(fn, *j) for j in jobs]
        return [f.result() for f in fut]


# ------------------------------------------------------------------ formulas
def Q(x):
    return 0.5 * erfc(x / np.sqrt(2))


def ser_qam(m, snr):
    r = np.sqrt(m)
    p = 2 * (1 - 1 / r) * Q(np.sqrt(3 * np.asarray(snr) / (m - 1)))
    return p * (2 - p)


def gray(m):
    n = np.arange(int(np.sqrt(m)))
    return n ^ (n >> 1)


def hamming(m):
    g = gray(m)
    return np.array([[bin(a ^ b).count("1") for b in g] for a in g])


def ber_qam(m, snr):
    """Exact BER of Gray square QAM (sum over all decision regions of the sqrt(M)-PAM axes)."""
    r = int(np.sqrt(m))
    snr = np.atleast_1d(np.asarray(snr, dtype=float))
    d = np.sqrt(3 * snr / (m - 1))                  # half distance / noise std per axis
    a = 2 * np.arange(r) - (r - 1)
    edge = np.concatenate([[-np.inf], a[:-1] + 1, [np.inf]])
    ham, out = hamming(m), np.zeros_like(snr)
    for i in range(r):
        for j in range(r):
            if i != j:
                lo, hi = (edge[j] - a[i], edge[j + 1] - a[i])
                if j < i:
                    lo, hi = -hi, -lo
                out += ham[i, j] * (Q(lo * d) - (Q(hi * d) if np.isfinite(hi) else 0))
    return out / (r * np.log2(r))


def snr_for_ser(m, target):
    from scipy.optimize import brentq
    return 10 ** (brentq(lambda x: np.log(ser_qam(m, 10 ** (x / 10)) / target), 1, 30) / 10)


SNR_T = snr_for_ser(16, 1e-3)


def band(kE_f, B):
    fl = (np.arange(NF) + 0.5) * B / NF
    return np.interp(np.log(fl), np.log(P.F_GRID), np.asarray(kE_f))


def snr_mmse(kE_f, B, E):
    g = 4 * P.photon_flux * band(kE_f, B) ** 2 / B
    E = np.atleast_1d(E)
    return 1 / np.mean(1 / (1 + g[None] * E[:, None] ** 2), axis=1) - 1


def E_req(kE_f, B, target=SNR_T, fl_grid=False):
    """rms field (V/m) for which the MMSE output SNR reaches target (bisection in log E)."""
    g = 4 * P.photon_flux * (kE_f if fl_grid else band(kE_f, B)) ** 2 / B
    lo, hi = -9.0, 6.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if 1 / np.mean(1 / (1 + g * 10 ** (2 * mid))) - 1 < target:
            lo = mid
        else:
            hi = mid
    return 10 ** hi


# -------------------------------------------------------------- optimisation
def _gains(name, x, fl, **kw):
    """rho21 and the complex gains of Re/Im rho21 at [0, fl...] from ONE eigendecomposition of the Liouvillian."""
    arch = M.ARCHS[name]
    H, c = M.operators(arch, x, g_transit=KW["g_transit"], **kw)
    L0 = nl.liouvillian(H, c)
    rho = nl.steady_state(L0, check=False).rho
    k = arch.signal_step
    src = nl.commutator_superop(nl.coupling_operator(arch.N, k, k + 1)) @ nl.vec(rho)
    lam, V = np.linalg.eig(L0)
    w = V[1] * np.linalg.solve(V, src)
    keep = np.abs(lam) > 1e-3 * P.gamma_ryd[1]          # the stationary mode carries no response (Tr = 0)
    lam, w = lam[keep], w[keep]
    om = 2 * np.pi * np.concatenate([[0.0], fl])[:, None]
    Xp, Xm = (w / (1j * om - lam)).sum(1), (w / (-1j * om - lam)).sum(1)
    return rho[1, 0], (Xp + Xm.conj()) / 2, (Xp - Xm.conj()) / 2j


def _kE(name, r21, Gr, Gi):
    arch = M.ARCHS[name]
    return np.abs(M.readout(r21, Gr, Gi, "bcod", KW["L"])[1:]) * arch.mu[arch.signal_step] / P.hbar


def kE_fast(name, x, fl):
    """|kappa_E(f)| at the frequencies fl; same linear response as model.response (compared in `verify`)."""
    return _kE(name, *_gains(name, x, fl))


def _grid(B):
    return (np.arange(NF) + 0.5) * B / NF


def cost(name, x, B):
    return 20 * np.log10(E_req(kE_fast(name, x, _grid(B)), B, fl_grid=True) / 1e-3)     # dB(mV/m)


def _nm(name, B, starts, maxfev, fn=None):
    """Nelder-Mead in (log Omega, Delta/MHz) from each start; fn(name, x, B) is the cost (default: shot-noise E_req)."""
    from scipy.optimize import minimize
    fn = fn or cost
    lo, hi = np.log(1e-4 * MHz), np.log(P.OMEGA_MW_MAX)

    def to_x(u):
        x = np.array(u, dtype=float)
        x[0::2] = np.exp(np.clip(x[0::2], lo, hi))
        x[1::2] = np.clip(x[1::2], -30, 30) * MHz
        return x
    best = (np.inf, None)
    for x0 in starts:
        u = np.array(x0, dtype=float)
        u[0::2] = np.log(np.maximum(u[0::2], 1e-4 * MHz))
        u[1::2] /= MHz
        s = np.vstack([u, u + np.diag(np.tile([0.3, 1.0], len(u) // 2))])
        r = minimize(lambda v: fn(name, to_x(v), B), u, method="Nelder-Mead",
                     options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-3, initial_simplex=s))
        x = to_x(r.x)
        for c, y in ((r.fun, x), (fn(name, x0, B), np.array(x0, dtype=float))):
            if c < best[0]:
                best = (c, y)
    return best


def _opt_B(B, par, maxfev=500):
    res = D._load("transit")
    old = np.load(os.path.join(OUT, "optimum_transit.npy"), allow_pickle=True).item()[B]
    parent = {c: p for p, c in D.NEST.items()}
    cur = {}
    c0 = {k: np.array([E_req(kf, B) for kf in res[k]["K"]]) for k in M.ARCHS}
    for rnd in range(3):
        jobs = []
        for k, arch in M.ARCHS.items():
            if rnd == 0:
                starts = list(res[k]["X"][np.argsort(c0[k])[:4]]) + [old[k][1]]
            else:
                starts = [cur[k][1]]
                if k in parent:
                    starts += [np.concatenate([cur[parent[k]][1], [w * MHz, 0.0]]) for w in (0.1, 1e-4)]
                if k in D.NEST:
                    starts.append(cur[D.NEST[k]][1][:2 * len(arch.mw_steps)])
            jobs += [(k, B, [x], maxfev) for x in starts]
        for j, c in zip(jobs, par(_nm, jobs)):
            if j[0] not in cur or c[0] < cur[j[0]][0]:
                cur[j[0]] = c
    for _ in range(2):                                 # final pass: parent at the child's optimum
        for pa, ch in D.NEST.items():
            x = cur[ch][1][:2 * len(M.ARCHS[pa].mw_steps)]
            c = cost(pa, x, B)
            if c < cur[pa][0]:
                cur[pa] = (c, x)
    return cur


def opt():
    with Pool() as par:
        o = {B: _opt_B(B, par) for B in BS}
    np.save(os.path.join(OUT, "ser_optimum.npy"), o, allow_pickle=True)
    _table(o)


def _table(o):
    old = np.load(os.path.join(OUT, "optimum_transit.npy"), allow_pickle=True).item()
    print(f"\n== rms field for 16-QAM SER = 1e-3 (post SNR {10 * np.log10(SNR_T):.2f} dB), mV/m; dB relative to 4L ==")
    for B in BS:
        print(f"  B = {B / 1e6:g} MHz")
        for k in M.ARCHS:
            c, x = o[B][k]
            print(f"    {k:4s} {10 ** (c / 20):9.3f} mV/m  {c - o[B]['4L'][0]:+7.2f} dB | at the capacity optimum "
                  f"{10 ** (cost(k, old[B][k][1], B) / 20):9.3f} | " +
                  " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(M.ARCHS[k].controls(), x)))


def _opt():
    return np.load(os.path.join(OUT, "ser_optimum.npy"), allow_pickle=True).item()


# --------------------------------------------------------------- Monte Carlo
def _frame(m, n, rng):
    r = int(np.sqrt(m))
    i = rng.integers(0, r, (2, *np.atleast_1d(n)))
    s = (2 * i[0] - (r - 1) + 1j * (2 * i[1] - (r - 1))) / np.sqrt(2 * (m - 1) / 3)
    return i, s


def _errors(m, i, s_hat):
    r = int(np.sqrt(m))
    a = np.sqrt(2 * (m - 1) / 3)
    j = np.clip(np.round((np.array([s_hat.real, s_hat.imag]) * a + r - 1) / 2), 0, r - 1).astype(int)
    ham = hamming(m)
    return np.count_nonzero((j != i).any(0)), int(ham[i, j].sum())


def _detect(Y, H, g, i, m, rng, nrep):
    """Y: noiseless received spectra (frames, n), normalised so that Y = H S (|S|^2 = 1 mean); noise variance 1/g.
    Unbiased linear MMSE equaliser, nrep noise realisations -> (ser, ber)."""
    W = np.conj(H) / (np.abs(H) ** 2 + 1 / g)
    b = np.mean(W * H).real
    es = eb = 0
    for _ in range(nrep):
        N = np.sqrt(0.5 / g) * (rng.standard_normal(Y.shape) + 1j * rng.standard_normal(Y.shape))
        a, c = _errors(m, i, np.fft.ifft(W * (Y + N), axis=-1, norm="ortho") / b)
        es, eb = es + a, eb + c
    return es / (Y.size * nrep), eb / (Y.size * nrep * np.log2(m))


def _H(name, x, f):
    """complex kappa_E(f) (1/(V/m)) at the frequencies f, and the optical LO phase used."""
    arch = M.ARCHS[name]
    rho, Gr, Gi, _ = M.response(arch, x, f, g_transit=KW["g_transit"])
    h = M.readout(rho[1, 0], Gr, Gi, "bcod", KW["L"])
    ph = np.arctan2(M.C_CHI * Gr[0].real, -M.C_CHI * Gi[0].real)
    return h[1:] * arch.mu[arch.signal_step] / P.hbar, rho, ph


def run_frames(name, x, B, ms, Es, nsym=250, nfr=12, dt=2e-9, seed=2, warm=4e-6):
    """Full time-dependent master equation (RK4), nonlinear Beer-Lambert read-out.
    ms[j], Es[j]: constellation and rms field of case j; every case has nfr periodic frames of nsym symbols (cyclic
    prefix `warm`), i.e. nsym tones f_k = k B/nsym, k = 1..nsym.  All cases are propagated as one batch.
    Returns H and, per case, (symbols, linear spectra H S, nonlinear spectra Y), both normalised by the field."""
    rng = np.random.default_rng(seed)
    arch, f = M.ARCHS[name], np.arange(1, nsym + 1) * B / nsym
    H, rho, ph = _H(name, x, f)
    I, S = [], []
    for m in ms:
        i, s = _frame(m, (nfr, nsym), rng)
        I.append(i); S.append(np.fft.fft(s, axis=-1, norm="ortho"))
    T = nsym / B
    nt = int(round(T / dt))
    assert abs(nt * dt - T) < 1e-15 and 2 * nsym < nt
    spec = np.zeros((2 * nt, len(ms) * nfr), dtype=complex)        # samples every dt/2 (RK4 midpoints)
    spec[1:nsym + 1] = np.concatenate(S).T * np.sqrt(2 / nsym)     # real waveform with <u^2> = <|s|^2> = 1
    u = np.real(np.fft.ifft(spec, axis=0) * 2 * nt)
    e = np.repeat(np.asarray(Es, dtype=float), nfr)
    u *= e * arch.mu[arch.signal_step] / P.hbar                    # signal Rabi frequency
    L0 = nl.liouvillian(*M.operators(arch, x, g_transit=KW["g_transit"]))
    W = nl.commutator_superop(nl.coupling_operator(arch.N, arch.signal_step, arch.signal_step + 1))
    X = np.repeat(nl.vec(rho).astype(complex)[:, None], e.size, 1)
    y = np.empty((nt, e.size), dtype=complex)

    def F(X, v):
        return L0 @ X + (W @ X) * v
    for n in range(-int(round(warm / dt)), nt):
        if n >= 0:
            y[n] = X[1]                                            # vec index of rho21 = 1 + N*0
        v0, v1, v2 = u[2 * n % (2 * nt)], u[(2 * n + 1) % (2 * nt)], u[(2 * n + 2) % (2 * nt)]
        k1 = F(X, v0); k2 = F(X + dt / 2 * k1, v1); k3 = F(X + dt / 2 * k2, v1); k4 = F(X + dt * k3, v2)
        X = X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    chi0, q = M.C_CHI * rho[1, 0], 0.5 * M.KP * KW["L"]
    out = np.exp(-q * chi0.imag) * np.real(np.exp(-1j * ph) * (np.exp(1j * q * (M.C_CHI * y - chi0)) - 1))
    Y = (np.fft.fft(out, axis=0)[1:nsym + 1] * 2 / nt / np.sqrt(2 / nsym) / e).T
    return H, [(I[j], H * S[j], Y[j * nfr:(j + 1) * nfr]) for j in range(len(ms))]


def _dist(YL, Y):
    return float(np.sqrt(np.sum(np.abs(Y - YL) ** 2) / np.sum(np.abs(YL) ** 2)))


MODS = (4, 16, 64)


def _mc_job(name, x, B, off, nrep=100):
    kf = kE_fast(name, x, _grid(B))
    ms = [m for m in MODS for _ in off]
    Es = np.concatenate([E_req(kf, B, snr_for_ser(m, 1e-3), True) * 10 ** (np.asarray(off) / 20) for m in MODS])
    g = 4 * P.photon_flux * kf ** 2 / B
    snr = np.array([1 / np.mean(1 / (1 + g * E ** 2)) - 1 for E in Es])
    H, fr = run_frames(name, x, B, ms, Es)
    rng = np.random.default_rng(5)
    r = {}
    for j, m in enumerate(ms):
        i, YL, Y = fr[j]
        gj = 4 * P.photon_flux * Es[j] ** 2 / B
        row = (Es[j], snr[j], *_detect(YL, H, gj, i, m, rng, nrep), *_detect(Y, H, gj, i, m, rng, nrep), _dist(YL, Y))
        r.setdefault(m, []).append(row)
    return {(name, B, m): dict(zip(("E", "snr", "lin_ser", "lin_ber", "ser", "ber", "dist"), np.array(v).T)) for m, v in r.items()}


def _check_job(name, x, dt, E):
    return [_dist(a, b) for _, a, b in run_frames(name, x, B_MAIN, [16], [E], nfr=2, dt=dt)[1]][0]


def mc(which=None, n_off=8):
    o = _opt()
    with Pool() as par:
        ks = list(M.ARCHS)
        for k, d in zip(ks, par(_check_job, [(k, o[B_MAIN][k][1], 2e-9, 1e-6) for k in ks])):
            D.line(f"RK4 vs linear response, {k}, E = 1 uV/m", "error -> 0", f"rel. rms {d:.1e}", "MATCH" if d < 1e-2 else "MISMATCH")
        r = {}
        for q in par(_mc_job, [(k, o[B_MAIN][k][1], B_MAIN, np.linspace(-12, 2, n_off)) for k in ks]):
            r.update(q)
    np.save(os.path.join(OUT, "ser_mc.npy"), r, allow_pickle=True)
    _mc_table(r)


def _mc_table(r):
    print(f"\n== B = {B_MAIN / 1e6:g} MHz: formula / linear-channel MC / master-equation MC (distortion: rms relative to the linear output) ==")
    for (k, B, m), d in r.items():
        for j in range(len(d["E"])):
            print(f"  {k:4s} {m:2d}-QAM E {d['E'][j] * 1e3:8.3f} mV/m SNR {10 * np.log10(d['snr'][j]):5.1f} dB | SER {ser_qam(m, d['snr'][j]):.1e} "
                  f"/ {d['lin_ser'][j]:.1e} / {d['ser'][j]:.1e} | BER {ber_qam(m, d['snr'][j])[0]:.1e} / {d['lin_ber'][j]:.1e} / {d['ber'][j]:.1e} "
                  f"| distortion {d['dist'][j]:.1e}")


def _dop_job(k, x):
    """Thermal average of model.response_doppler (same grid and detunings) with the fast solver."""
    v, w = M.velocity_grid()
    kc, acc = 2 * np.pi / P.lambda_c, [0.0, 0.0, 0.0]
    for vi, wi in zip(v, w):
        acc = [a + wi * g for a, g in zip(acc, _gains(k, x, _grid(B_MAIN), Dp=P.Delta_p - M.KP * vi, Dc=P.Delta_c + kc * vi))]
    return _kE(k, *acc)


def doppler():
    o = _opt()
    ks = list(M.ARCHS)
    with Pool() as par:
        r = dict(zip(ks, par(_dop_job, [(k, o[B_MAIN][k][1]) for k in ks])))
    np.save(os.path.join(OUT, "ser_doppler.npy"), r, allow_pickle=True)
    e = {k: 20 * np.log10(E_req(v, B_MAIN, fl_grid=True) / 1e-3) for k, v in r.items()}
    print(f"\n== Thermal average at the SAME operating points (not re-optimised), B = {B_MAIN / 1e6:g} MHz, 16-QAM SER 1e-3 ==")
    for k in ks:
        print(f"    {k:4s} {10 ** (e[k] / 20):9.3f} mV/m  {e[k] - e['4L']:+7.2f} dB vs 4L  ({e[k] - o[B_MAIN][k][0]:+.1f} dB vs atoms at rest)")


def verify():
    o = _opt()
    d = max(abs(c - 20 * np.log10(E_req(M.metrics(M.ARCHS[k], x, f=_grid(B), **KW)["kE_f"], B, fl_grid=True) / 1e-3))
            for B in BS for k, (c, x) in o[B].items())
    D.line("E_req at all 18 optima: eigendecomposition vs direct solver, same frequency grid", "same", f"max diff {d:.1e} dB",
           "MATCH" if d < 1e-3 else "MISMATCH")


def nest(n=24):
    """Is 6Lc < 5Lc < 4L real?  Many extra starts for the smaller architectures at B_MAIN (none for 6Lc), including
    random perturbations of the 6Lc optimum with the extra controls dropped."""
    o, res, rng = _opt()[B_MAIN], D._load("transit"), np.random.default_rng(11)
    jobs = []
    for k in ("4L", "5Lc"):
        m = 2 * len(M.ARCHS[k].mw_steps)
        c0 = np.array([E_req(kf, B_MAIN) for kf in res[k]["K"]])
        st = list(res[k]["X"][np.argsort(c0)[4:4 + n // 2]])
        st += [o["6Lc"][1][:m] * np.exp(rng.normal(0, 0.4, m)) for _ in range(n // 2)]
        jobs += [(k, B_MAIN, [x], 400) for x in st]
    with Pool() as par:
        r = par(_nm, jobs)
    for k in ("4L", "5Lc"):
        c = np.sort([q[0] for j, q in zip(jobs, r) if j[0] == k])
        print(f"  {k}: saved {o[k][0]:.3f} dB(mV/m); best of {n} extra starts {c[0]:.3f} ({np.sum(c < c[0] + 0.02)} starts within 0.02 dB); 6Lc saved {o['6Lc'][0]:.3f}")


PARTS = dict(opt=opt, nest=nest, verify=verify, mc=mc, doppler=doppler)

if __name__ == "__main__":
    for s in (sys.argv[1:] or list(PARTS)):
        if s == "plot":
            from .ser_plot import plot
            plot()
        else:
            PARTS[s]()
