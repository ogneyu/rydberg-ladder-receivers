"""Re-optimisation of every architecture WITH the thermal (Doppler) average (OPEN_ISSUES L1).
Run from <worktree>/python:

    python -m ladder6.dopt verify     # fast batched Doppler evaluator == model.kE_f_doppler (reference), grid convergence
    python -m ladder6.dopt screen     # random screening with Doppler            -> results/ladder6/dscreen_transit.npz
    python -m ladder6.dopt refine     # nesting-consistent capacity optimisation -> results/ladder6/doptimum_transit.npy
    python -m ladder6.dopt ser        # E_req (16-QAM, SER 1e-3) optimisation   -> results/ladder6/dser_optimum.npy
    python -m ladder6.dopt report     # tables: Doppler-free optimum vs Doppler optimum, ratios, controls

The Doppler-FREE results (optimum_*.npy, screen_*.npz, ser_optimum.npy, *_log.txt) are only read, never written.

Model: identical to model.response_doppler (1-D Maxwell-Boltzmann, 290 K, counter-propagating probe/coupling,
Delta_p -> Delta_p - kp v, Delta_c -> Delta_c + kc v, microwave Doppler neglected, same velocity grid), physical
variant (transit relaxation, 1-cm cell).  Speed-up: the Liouvillian is affine in v, L(v) = La + v Lb, so the steady
states of all velocity classes are one batched solve and the transfer functions follow from one batched
eigendecomposition per class (stationary mode dropped, as in ser._gains).  Checked against the direct solver.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np

from . import design as D
from . import model as M
from . import nl
from . import params as P

MHz = P.MHz
OUT = D.OUT
VAR = "transit"
KW = dict(D.VARIANTS[VAR])
L_CELL = KW.pop("L")
KC = 2 * np.pi / P.lambda_c
NJ = max(1, (os.cpu_count() or 2) - 2)
GRID = M.velocity_grid()


class Pool:
    def __enter__(self):
        from concurrent.futures import ProcessPoolExecutor
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ.setdefault(v, "1")           # one BLAS thread per worker (inherited by the spawned children)
        self.ex = ProcessPoolExecutor(NJ)
        return self

    def __exit__(self, *a):
        self.ex.shutdown()

    def __call__(self, fn, jobs):
        fut = [self.ex.submit(fn, *j) for j in jobs]
        return [f.result() for f in fut]


# ------------------------------------------------------------------ batched evaluator
def _liou(arch, ctrl, Dp, Dc, **kw):
    return nl.liouvillian(*M.operators(arch, ctrl, Dp=Dp, Dc=Dc, **kw))


def gains_doppler(arch, ctrl, f=P.F_GRID, grid=None, Dp=P.Delta_p, Dc=P.Delta_c, chunk=512, **kw):
    """Thermal averages of rho21 and of the complex Re/Im rho21 gains at [0, f...] (same convention as
    model.response); kw default to the physical variant."""
    kw = {**KW, **kw}
    v, wgt = GRID if grid is None else grid
    La = _liou(arch, ctrl, Dp, Dc, **kw)
    Lb = _liou(arch, ctrl, Dp - M.KP, Dc + KC, **kw) - La          # exact: L is affine in the optical detunings
    n, N = La.shape[0], arch.N
    tr = nl.vec(np.eye(N)).real
    scale = np.linalg.norm(La, 2)
    k = arch.signal_step
    Wsup = nl.commutator_superop(nl.coupling_operator(N, k, k + 1))
    om = 2 * np.pi * np.concatenate([[0.0], np.atleast_1d(f)])
    r21, Xp, Xm = 0.0, np.zeros(om.size, complex), np.zeros(om.size, complex)
    for s in range(0, v.size, chunk):
        vv, ww = v[s:s + chunk], wgt[s:s + chunk]
        A = La[None] + vv[:, None, None] * Lb[None]
        As = A.copy()
        As[:, 0, :] = tr * scale
        b = np.zeros((vv.size, n), complex)
        b[:, 0] = scale
        x = np.linalg.solve(As, b[..., None])[..., 0]                 # vec(rho) per class
        r21 = r21 + ww @ x[:, 1]
        src = x @ Wsup.T
        lam, V = np.linalg.eig(A)
        c = V[:, 1, :] * np.linalg.solve(V, src[..., None])[..., 0]
        c = np.where(np.abs(lam) > 1e-3 * P.gamma_ryd[1], c, 0.0) * ww[:, None]
        lam = np.where(np.abs(lam) > 1e-3 * P.gamma_ryd[1], lam, -1.0)
        Xp += np.einsum("vm,fvm->f", c, 1 / (1j * om[:, None, None] - lam[None]), optimize=True)
        Xm += np.einsum("vm,fvm->f", c, 1 / (-1j * om[:, None, None] - lam[None]), optimize=True)
    return r21, (Xp + Xm.conj()) / 2, (Xp - Xm.conj()) / 2j


_TCACHE = {}


def _real_basis(N):
    """T (n x n) with y = T vec(rho) real for Hermitian rho: rho_ii, then sqrt2 Re rho_ij, sqrt2 Im rho_ij (i < j)."""
    if N not in _TCACHE:
        n = N * N
        T = np.zeros((n, n), complex)
        r = 0
        for i in range(N):
            T[r, i + N * i] = 1.0
            r += 1
        for i in range(N):
            for j in range(i + 1, N):
                a, b = i + N * j, j + N * i              # vec index of rho_ij, rho_ji
                T[r, a], T[r, b] = 1 / np.sqrt(2), 1 / np.sqrt(2)
                T[r + 1, a], T[r + 1, b] = -1j / np.sqrt(2), 1j / np.sqrt(2)
                r += 2
        _TCACHE[N] = (T, np.linalg.inv(T))
    return _TCACHE[N]


def gains_doppler_real(arch, ctrl, f=P.F_GRID, grid=None, Dp=P.Delta_p, Dc=P.Delta_c, chunk=512, **kw):
    """Same result as gains_doppler, in the real (Hermitian) basis: real Liouvillian -> real eigendecomposition
    (~3x faster).  For a real system the gain of Re rho21 under real AM is H_Re(omega), of Im rho21 is H_Im(omega)."""
    kw = {**KW, **kw}
    v, wgt = GRID if grid is None else grid
    N = arch.N
    T, Ti = _real_basis(N)
    La = _liou(arch, ctrl, Dp, Dc, **kw)
    Lb = _liou(arch, ctrl, Dp - M.KP, Dc + KC, **kw) - La
    Ra, Rb = (T @ La @ Ti).real, (T @ Lb @ Ti).real
    n = Ra.shape[0]
    k = arch.signal_step
    Ws = (T @ nl.commutator_superop(nl.coupling_operator(N, k, k + 1)) @ Ti).real
    tr = (nl.vec(np.eye(N)) @ Ti).real                     # trace row in the real basis
    out21 = Ti[1]                                          # rho21 = out21 . y (complex row)
    rows = np.vstack([out21.real, out21.imag])             # Re rho21, Im rho21 (y real)
    scale = np.linalg.norm(Ra, 2)
    om = 2 * np.pi * np.concatenate([[0.0], np.atleast_1d(f)])
    r21, G = 0.0, np.zeros((2, om.size), complex)
    for s in range(0, v.size, chunk):
        vv, ww = v[s:s + chunk], wgt[s:s + chunk]
        A = Ra[None] + vv[:, None, None] * Rb[None]
        As = A.copy()
        As[:, 0, :] = tr * scale
        b = np.zeros((vv.size, n))
        b[:, 0] = scale
        y = np.linalg.solve(As, b[..., None])[..., 0]
        r21 = r21 + ww @ (y @ out21)
        src = y @ Ws.T
        lam, V = np.linalg.eig(A)
        coef = np.linalg.solve(V, src[..., None].astype(complex))[..., 0]          # (v, m)
        keep = np.abs(lam) > 1e-3 * P.gamma_ryd[1]
        res = np.einsum("rn,vnm->rvm", rows, V) * np.where(keep, coef, 0.0)[None] * ww[None, :, None]
        lam = np.where(keep, lam, -1.0)
        G += np.einsum("rvm,fvm->rf", res, 1 / (1j * om[:, None, None] - lam[None]), optimize=True)
    return r21, G[0], G[1]


def kE_dopp(name, ctrl, f=P.F_GRID, grid=None, **kw):
    """|kappa_E(f)| (m/V... per V/m) with the thermal average, BCOD read-out, 1-cm cell; also probe transmission."""
    arch = M.ARCHS[name]
    r, Gr, Gi = gains_doppler_real(arch, ctrl, f, grid, **kw)
    H = M.readout(r, Gr, Gi, "bcod", L_CELL)
    return np.abs(H[1:]) * arch.mu[arch.signal_step] / P.hbar, float(np.exp(-0.5 * M.KP * L_CELL * (M.C_CHI * r).imag))


def cap(name, x, B, E=P.E_sig[0]):
    return M.capacity(kE_dopp(name, x)[0], B, E) / 1e6


# ------------------------------------------------------------------ verify
def verify():
    print("\n== Batched Doppler evaluator vs model.kE_f_doppler (direct, per class) ==")
    opt = np.load(os.path.join(OUT, f"optimum_{VAR}.npy"), allow_pickle=True).item()
    B = 5e6
    worst = 0.0
    for k in M.ARCHS:
        x = opt[B][k][1]
        t0 = time.time()
        ref, Tr = M.kE_f_doppler(M.ARCHS[k], x, L=L_CELL, **KW)
        t1 = time.time()
        new, Tn = kE_dopp(k, x)
        t2 = time.time()
        e = float(np.max(np.abs(new - ref) / np.max(ref)))
        dc = abs(cap(k, x, B) / (M.capacity(ref, B, P.E_sig[0]) / 1e6) - 1)
        worst = max(worst, e, dc)
        print(f"   {k:4s}: max |dk|/max k = {e:.1e}, capacity rel. diff {dc:.1e}, transmission {Tr:.4f}/{Tn:.4f}; "
              f"time direct {t1 - t0:5.1f} s, batched {t2 - t1:5.2f} s")
    D.line("batched Doppler evaluator == model.kE_f_doppler at the 6 Doppler-free optima (B = 5 MHz)", "same",
           f"max rel diff {worst:.1e}", "MATCH" if worst < 1e-6 else "MISMATCH")


# ------------------------------------------------------------------ objectives
GRID_FAST = M.velocity_grid(0.3, 30.0, 4.0)        # 455 classes, capacity within 0.2 % of GRID at the old optima
E0 = P.E_sig[0]


def _ser():
    from . import ser as S
    return S


def objective(metric, name, x, B, grid=None):
    """Value to MINIMISE: 'cap' -> -capacity (Mbit/s, E = 1 mV/m); 'ser' -> E_req (dB mV/m) for 16-QAM SER 1e-3."""
    if metric == "cap":
        return -M.capacity(kE_dopp(name, x, grid=grid)[0], B, E0) / 1e6
    S = _ser()
    fl = S._grid(B)
    return 20 * np.log10(S.E_req(kE_dopp(name, x, f=fl, grid=grid)[0], B, fl_grid=True) / 1e-3)


def _to_x(u):
    lo, hi = np.log(1e-4 * MHz), np.log(P.OMEGA_MW_MAX)
    x = np.array(u, dtype=float)
    x[0::2] = np.exp(np.clip(x[0::2], lo, hi))
    x[1::2] = np.clip(x[1::2], -P.DELTA_MW_MAX / MHz, P.DELTA_MW_MAX / MHz) * MHz
    return x


def _to_u(x):
    u = np.array(x, dtype=float)
    u[0::2] = np.log(np.maximum(u[0::2], 1e-4 * MHz))
    u[1::2] /= MHz
    return u


def nm_job(metric, name, B, x0, maxfev):
    """Nelder-Mead on the fast grid from x0; the start and the end point are re-evaluated on the full grid and the
    better one is returned as (value_full_grid, x)."""
    from scipy.optimize import minimize
    u = _to_u(x0)
    s = np.vstack([u, u + np.diag(np.tile([0.4, 2.0], len(u) // 2))])
    r = minimize(lambda q: objective(metric, name, _to_x(q), B, GRID_FAST), u, method="Nelder-Mead",
                 options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-4, initial_simplex=s))
    cand = [(objective(metric, name, _to_x(r.x), B), _to_x(r.x)), (objective(metric, name, np.asarray(x0, float), B),
                                                                   np.asarray(x0, float))]
    return min(cand, key=lambda c: c[0])


def eval_job(metric, name, B, x):
    return objective(metric, name, x, B)


# ------------------------------------------------------------------ screening with Doppler
N_SCREEN = {"4L": 150, "5L": 400, "6La": 600, "6Lb": 600, "5Lc": 400, "6Lc": 600}


def _screen_job(name, X):
    return np.array([kE_dopp(name, x, grid=GRID_FAST)[0] for x in X], dtype=np.float32)


def screen():
    print(f"\n== Random screening WITH Doppler (fast grid, {GRID_FAST[0].size} classes), variant {VAR} ==")
    out = {}
    with Pool() as par:
        jobs, meta = [], []
        for k, arch in M.ARCHS.items():
            X = M.sample_controls(arch, N_SCREEN[k], np.random.default_rng(D.SEED + 7))
            for part in np.array_split(np.arange(len(X)), NJ):
                jobs.append((k, X[part]))
                meta.append(k)
            out[f"{k}_X"] = X
        t0 = time.time()
        res = par(_screen_job, jobs)
    for k in M.ARCHS:
        out[f"{k}_K"] = np.concatenate([r for m, r in zip(meta, res) if m == k])
    np.savez_compressed(os.path.join(OUT, f"dscreen_{VAR}.npz"), **out)
    print(f"   {sum(N_SCREEN.values())} points in {time.time() - t0:.0f} s -> results/ladder6/dscreen_{VAR}.npz")


def _dscreen():
    d = np.load(os.path.join(OUT, f"dscreen_{VAR}.npz"))
    return {k: (d[f"{k}_X"], d[f"{k}_K"]) for k in M.ARCHS}


# ------------------------------------------------------------------ nesting-consistent optimisation
def _old_optima(metric):
    """Doppler-free optima of the earlier study (read only): {B: {arch: x}}."""
    fn = "optimum_transit.npy" if metric == "cap" else "ser_optimum.npy"
    o = np.load(os.path.join(OUT, fn), allow_pickle=True).item()
    return {B: {k: np.asarray(v[1], float) for k, v in d.items()} for B, d in o.items()}


def _screen_value(metric, kf, B):
    if metric == "cap":
        return -M.capacity(kf, B, E0) / 1e6
    S = _ser()
    return 20 * np.log10(S.E_req(kf, B) / 1e-3)


def optimise(metric="cap", Bs=D.B_OPT, n_screen=2, maxfev=300, rounds=3):
    """Same nesting rules as design.refine / ser._opt_B, on the Doppler-averaged model.
    Round 0 starts: the n_screen best Doppler screening points, the Doppler-free optima of the architecture for the
    same metric at every bandwidth, and the Doppler-free optimum for the other metric at the same bandwidth.  Later rounds: own optimum, parent optimum + extra field (0.1 MHz and ~off),
    child optimum projected.  Final pass: parent evaluated at the child's optimum."""
    scr = _dscreen()
    olds = [_old_optima("cap"), _old_optima("ser")]
    parent = {c: p for p, c in D.NEST.items()}
    cur = {B: {} for B in Bs}
    t0 = time.time()
    with Pool() as par:
        for rnd in range(rounds):
            jobs = []
            for B in Bs:
                for k, arch in M.ARCHS.items():
                    if rnd == 0:
                        X, K = scr[k]
                        v = np.array([_screen_value(metric, kf, B) for kf in K])
                        starts = list(X[np.argsort(v)[:n_screen]])
                        starts += [olds[0 if metric == "cap" else 1][b][k] for b in sorted(olds[0])]
                        starts.append(olds[1 if metric == "cap" else 0][B][k])
                    else:
                        starts = [cur[B][k][1]]
                        if k in parent:
                            starts += [np.concatenate([cur[B][parent[k]][1], [w * MHz, 0.0]]) for w in (0.1, 1e-4)]
                        if k in D.NEST:
                            starts.append(cur[B][D.NEST[k]][1][:2 * len(arch.mw_steps)])
                    jobs += [(metric, k, B, x, maxfev) for x in starts]
            for j, r in zip(jobs, par(nm_job, jobs)):
                _, k, B = j[:3]
                if k not in cur[B] or r[0] < cur[B][k][0]:
                    cur[B][k] = r
            print(f"   round {rnd}: {len(jobs)} Nelder-Mead runs, {time.time() - t0:.0f} s elapsed", flush=True)
        for _ in range(2):                                   # final nesting pass (full grid)
            jobs = [(metric, pa, B, cur[B][ch][1][:2 * len(M.ARCHS[pa].mw_steps)]) for B in Bs for pa, ch in D.NEST.items()]
            for j, val in zip(jobs, par(eval_job, jobs)):
                _, pa, B, x = j
                if val < cur[B][pa][0]:
                    print(f"   nesting pass raised {pa} at B = {B / 1e6:g} MHz: {cur[B][pa][0]:.4f} -> {val:.4f}")
                    cur[B][pa] = (val, x)
    fn = "doptimum_transit.npy" if metric == "cap" else "dser_optimum.npy"
    np.save(os.path.join(OUT, fn), cur, allow_pickle=True)
    print(f"   -> results/ladder6/{fn}")
    return cur


def refine():
    print(f"\n== Capacity optimisation WITH Doppler (variant {VAR}, E = {E0 * 1e3:g} mV/m, NJ = {NJ}) ==")
    optimise("cap")


def ser():
    print(f"\n== E_req (16-QAM, SER 1e-3) optimisation WITH Doppler (variant {VAR}, NJ = {NJ}) ==")
    optimise("ser", maxfev=300)


def nestcheck(metric="cap", B=1e6, pairs=(("5L", "6La"), ("5Lc", "6Lc")), n=24, maxfev=400):
    """Is a measured gain of the extra level real?  Many extra starts for the PARENT at bandwidth B: further
    Doppler-screening points and random perturbations of the child optimum with the extra controls dropped."""
    fn = "doptimum_transit.npy" if metric == "cap" else "dser_optimum.npy"
    o, scr, rng = np.load(os.path.join(OUT, fn), allow_pickle=True).item()[B], _dscreen(), np.random.default_rng(11)
    print(f"\n== Nesting check WITH Doppler, metric {metric}, B = {B / 1e6:g} MHz ({n} extra starts per parent) ==")
    jobs = []
    for pa, ch in pairs:
        m = 2 * len(M.ARCHS[pa].mw_steps)
        X, K = scr[pa]
        v = np.array([_screen_value(metric, kf, B) for kf in K])
        st = list(X[np.argsort(v)[2:2 + n // 2]])
        xc = o[ch][1][:m]
        for _ in range(n - n // 2):
            y = xc.copy()
            y[0::2] *= np.exp(rng.normal(0, 0.4, m // 2))
            y[1::2] += rng.normal(0, 2.0, m // 2) * MHz
            st.append(y)
        jobs += [(metric, pa, B, x, maxfev) for x in st]
    with Pool() as par:
        r = par(nm_job, jobs)
    for pa, ch in pairs:
        c = np.sort([q[0] for j, q in zip(jobs, r) if j[1] == pa])
        sg = -1 if metric == "cap" else 1
        print(f"   {pa}: saved {sg * o[pa][0]:.4f}; best of {n} extra starts {sg * c[0]:.4f} "
              f"({np.sum(c < c[0] + 0.01 * abs(c[0]))} within 1 %); child {ch} saved {sg * o[ch][0]:.4f}")


# ------------------------------------------------------------------ report
def _ratios(c, lower_better=False):
    """Child/parent ratios; for the SER metric (dB) the differences child - parent are returned instead."""
    if lower_better:
        d = lambda a, b: c[a] - c[b]                                            # noqa: E731
        b6, bo = min(c["6La"], c["6Lb"], c["6Lc"]), min(c["4L"], c["5L"], c["5Lc"])
        return (f"5L-4L {d('5L', '4L'):+.2f} dB | 6La-5L {d('6La', '5L'):+.2f}, 6Lb-5L {d('6Lb', '5L'):+.2f} | "
                f"5Lc-4L {d('5Lc', '4L'):+.2f}, 6Lc-5Lc {d('6Lc', '5Lc'):+.2f} | best 6-level - best other {b6 - bo:+.2f} dB")
    r = D._r
    return (f"5L/4L = {r(c['5L'], c['4L']):.2f} | 6La/5L = {r(c['6La'], c['5L']):.3f}, 6Lb/5L = {r(c['6Lb'], c['5L']):.2f} | "
            f"5Lc/4L = {r(c['5Lc'], c['4L']):.3f}, 6Lc/5Lc = {r(c['6Lc'], c['5Lc']):.3f} | best 6-level / best other = "
            f"{r(max(c['6La'], c['6Lb'], c['6Lc']), max(c['4L'], c['5L'], c['5Lc'])):.3f}")


def _report_metric(metric, par):
    fn = "doptimum_transit.npy" if metric == "cap" else "dser_optimum.npy"
    path = os.path.join(OUT, fn)
    if not os.path.exists(path):
        print(f"   ({fn} missing: run `{'refine' if metric == 'cap' else 'ser'}` first)")
        return None
    new = np.load(path, allow_pickle=True).item()
    old_fn = "optimum_transit.npy" if metric == "cap" else "ser_optimum.npy"
    old = np.load(os.path.join(OUT, old_fn), allow_pickle=True).item()
    sgn = -1 if metric == "cap" else 1                      # stored values: cap -> C (positive), ser -> dB
    jobs = [(metric, k, B, np.asarray(old[B][k][1], float)) for B in sorted(new) for k in M.ARCHS]
    at_old = dict(((j[2], j[1]), v) for j, v in zip(jobs, par(eval_job, jobs)))
    unit = "Mbit/s" if metric == "cap" else "dB(mV/m)"
    head = ("capacity C (E = 1 mV/m)" if metric == "cap" else "E_req for 16-QAM SER 1e-3 (lower = better)")
    print(f"\n== {head}, {unit}: Doppler-free optimum | same point with Doppler | re-optimised with Doppler ==")
    rows = {}
    for B in sorted(new):
        print(f"  B = {B / 1e6:g} MHz")
        c_old, c_dop, c_new = {}, {}, {}
        for k, arch in M.ARCHS.items():
            c_old[k] = old[B][k][0]
            c_dop[k] = sgn * at_old[B, k]
            c_new[k] = sgn * new[B][k][0]
            gain = (f"x{D._r(c_new[k], c_dop[k]):6.2f}" if metric == "cap" else f"{c_new[k] - c_dop[k]:+6.2f} dB")
            print(f"    {k:4s} {c_old[k]:9.3f} | {c_dop[k]:9.3f} | {c_new[k]:9.3f}  (re-optimisation {gain}) | controls (MHz) "
                  + " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(arch.controls(), new[B][k][1])))
        lb = metric != "cap"
        print("    Doppler-free optima      : " + _ratios(c_old, lb))
        print("    Doppler, old points      : " + _ratios(c_dop, lb))
        print("    Doppler, re-optimised    : " + _ratios(c_new, lb))
        rows[B] = (c_old, c_dop, c_new)
    return rows


def _plot(rows, metric):
    from .design import plt
    INK, INK2, GRID_C = "#191919", "#666666", "#e6e6e6"
    S = [("Doppler-free optimum (atoms at rest)", "#9c9c9c", "o", "none"),
         ("same operating point, with Doppler", "#f47230", "s", None),
         ("re-optimised with Doppler", "#257de0", "D", None)]
    Bs = sorted(rows)
    ks = list(M.ARCHS)
    fig, axs = plt.subplots(1, len(Bs), figsize=(4.0 * len(Bs), 3.6), sharey=True)
    for ax, B in zip(axs, Bs):
        for j, (lab, col, mk, fc) in enumerate(S):
            y = [rows[B][j][k] for k in ks]
            ax.plot(np.arange(len(ks)) + (j - 1) * 0.18, y, ls="none", marker=mk, ms=7, mew=1.6, color=col,
                    mfc=col if fc is None else fc, mec=col if fc is not None else "white", label=lab)
        ax.set_xticks(range(len(ks)), ks)
        ax.set_title(f"B = {B / 1e6:g} MHz", fontsize=9, color=INK)
        ax.grid(True, axis="y", which="major", color=GRID_C, lw=0.7)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(colors=INK2, labelsize=8)
        if metric == "cap":
            ax.set_yscale("log")
    if metric == "cap":
        axs[0].set_ylabel("capacity at E = 1 mV/m (Mbit/s)", color=INK, fontsize=9)
    else:
        axs[0].set_ylabel("E_req, 16-QAM SER 1e-3 (dB mV/m, lower = better)", color=INK, fontsize=9)
    axs[0].legend(fontsize=7, frameon=False, loc="lower left" if metric == "cap" else "upper left")
    fig.suptitle("Physical variant (transit, 1-cm cell), 290 K thermal average", fontsize=9, color=INK2)
    D.save(fig, "dopt_capacity.png" if metric == "cap" else "dopt_ser.png")


def report():
    with Pool() as par:
        for metric in ("cap", "ser"):
            rows = _report_metric(metric, par)
            if rows:
                _plot(rows, metric)


if __name__ == "__main__":
    for s in sys.argv[1:]:
        globals()[s]()
