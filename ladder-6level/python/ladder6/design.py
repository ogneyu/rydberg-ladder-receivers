"""6-level design study.  Run from <worktree>/python:

    python -m ladder6.design                 # all parts
    python -m ladder6.design levels check    # selected parts
Parts:
  levels : ARC check of the registry + screening of the candidate 6th levels (needs the ARC package)
  check  : model validity, cross-check against the mc-raqr-5level code, nesting 6 -> 5 levels
  screen : random search of every architecture under the same constraints (saved to results/ladder6/screen_*.npz)
  compare: DC sensitivity vs flat bandwidth, and shot-noise-limited capacity per bandwidth (from the screening)
  refine : nesting-consistent Nelder-Mead optimisation of the capacity (physical variant); refine_paperlike: same, paper-like
  doppler: re-evaluation of the optima with a thermal velocity average (robustness check, ~30 min)
  dualband: dual-band 6-level receiver (6.945 + 34.93 GHz in one cell) vs two separate 4-level receivers
  nestfix: final nesting pass on the saved optima (parent evaluated at the child's optimum)
  fitsets: screen + compare + refine on the parameter sets fitted to each paper (needs the two `run_figs fit` outputs)
Every comparison prints "[STATUS] tag | expected | sim | note".  Figures -> <worktree>/results/ladder6/.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import model as M  # noqa: E402
from . import params as P  # noqa: E402
from . import nl  # noqa: E402

MHz = P.MHz
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "ladder6")
os.makedirs(OUT, exist_ok=True)
SEED = 2026


def line(tag, exp, sim, status, note=""):
    print(f"[{status}] {tag} | expected: {exp} | sim: {sim}" + (f" | {note}" if note else ""))


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=130)
    plt.close(fig)
    print(f"   -> results/ladder6/{name}")


# --------------------------------------------------------------------------- #
def levels():
    print("\n== ARC: registry literals and candidate 6th levels ==")
    import arc_cs as A
    S = P.STATES
    live = dict(mu12=A.dipole(S[0], .5, S[1], 1.5), mu34=A.dipole(S[2], 2.5, S[3], 1.5),
                mu45=A.dipole(S[3], 1.5, S[4], .5), mu56=A.dipole(S[4], .5, S[5], -.5))
    for k, v in live.items():
        assert abs(P.REG[k]["value"] / (v * A.E_A0) - 1) < 1e-4, k
    for k, (a, b) in dict(f34=(2, 3), f45=(3, 4), f56=(4, 5)).items():
        assert abs(P.REG[k]["value"] / A.freq(S[a], S[b]) - 1) < 1e-4, k
    g = [A.decay_rate(s, 290) for s in S[2:]]
    assert np.allclose(P.gamma_ryd, g, rtol=1e-3)
    line("registry vs live ARC (dipoles, frequencies, decay rates)", "agree", "agree to < 1e-4", "MATCH")
    chain = [(S[2], 2.5), (S[3], 1.5), (S[4], .5)]
    fields = {"AUX 6.945": A.freq(S[2], S[3]), "SIG 37.367": A.freq(S[3], S[4])}
    print("   candidate |6> coupled to 48S1/2 m1/2 (dipole >= 100 e a0), all fields must stay clear of other transitions:")
    print("   state     m6   q  dir  f (GHz)  dipole   nearest crosstalk (GHz)        separation from the other fields")
    rows = []
    for lab, s6, f, _ in A.transitions_from(S[4], 1e9, 200e9, 44, 52):
        if s6 == S[3]:
            continue                      # 48P3/2 = |4>, already used
        up = A.energy(s6) > A.energy(S[4])
        for q in (1, 0, -1):
            m6 = .5 + q if up else .5 - q
            if abs(m6) > s6[2]:
                continue
            d = A.dipole(S[4], .5, s6, m6)
            if d < 100:
                continue
            worst = []
            for s, m in chain + [(s6, m6)]:
                tgt = s6 if s == S[4] else (S[4] if s == s6 else None)
                nb = A.field_neighbors(s, m, f, q, target=tgt)
                if nb:
                    worst.append((nb[0][0], f"new field on {A.label(s)} -> {nb[0][1]}"))
            for fn, f0 in fields.items():
                nb = A.field_neighbors(s6, m6, f0, +1)
                if nb:
                    worst.append((nb[0][0], f"{fn} on {A.label(s6)} -> {nb[0][1]}"))
            w = min(worst)
            sep = min(abs(f - f0) for f0 in fields.values())
            rows.append((min(w[0], sep), lab, m6, q, up, f, d, w, sep))
            print(f"   {lab:8s} {m6:+.1f} {q:+d} {'up ' if up else 'dn '} {f / 1e9:8.3f} {d:7.1f}   {w[0] / 1e9:6.3f} ({w[1]})  {sep / 1e9:6.2f}")
    # figure of merit: dipole (signal / dressing strength) x clearance (GHz)
    best = max(rows, key=lambda r: r[6] * min(r[0], 2e9))
    line("chosen 6th level", "strong dipole, >= 1 GHz clearance", f"{best[1]} m={best[2]:+.1f} (q={best[3]:+d}), {best[5] / 1e9:.3f} GHz, "
         f"{best[6]:.0f} e a0, clearance {best[0] / 1e9:.2f} GHz", "INFO", "criterion: dipole x min(clearance, 2 GHz)")


# --------------------------------------------------------------------------- #
def _mcraqr():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "mc-raqr-5level", "python")
    if not os.path.isdir(os.path.join(path, "mcraqr")):
        return None
    if path not in sys.path:
        sys.path.insert(0, path)
    from mcraqr import model as MC
    return MC


def check():
    print("\n== Model checks ==")
    rng = np.random.default_rng(1)
    for name, arch in M.ARCHS.items():
        worst = dict(herm=0, trace=0, mineig=0, res=0)
        for x in M.sample_controls(arch, 30, rng):
            rho, L0, info = M.steady(arch, x)
            d = nl.check_density_matrix(rho)
            worst["herm"] = max(worst["herm"], d["herm_err"]); worst["trace"] = max(worst["trace"], d["trace_err"])
            worst["mineig"] = min(worst["mineig"], d["min_eig"]); worst["res"] = max(worst["res"], info.residual)
        ok = worst["herm"] < 1e-8 and worst["trace"] < 1e-12 and worst["mineig"] > -1e-10
        line(f"density-matrix validity {name} (30 random controls)", "valid",
             f"herm {worst['herm']:.1e}, trace {worst['trace']:.1e}, min eig {worst['mineig']:.1e}, residual {worst['res']:.1e}",
             "MATCH" if ok else "MISMATCH")
    MC = _mcraqr()
    f = np.array([1e4, 1e6, 1e7])
    if MC is None:
        line("cross-check with mc-raqr-5level code", "-", "branch not found", "BLOCKED")
    else:
        e5, e4 = 0.0, 0.0
        for x in M.sample_controls(M.ARCHS["5L"], 20, rng):
            Oa, Da, Oy, Dx = x
            kw = dict(g2=P.gamma2, g_ryd=P.gamma_ryd[:3])
            r_mc = MC.rho21_5(Oy, Oa, Da, Dc=0.0, Dx=Dx, **kw)
            Gr_mc, Gi_mc = MC.transfer5(np.concatenate([[0.0], f]), Oy, Oa, Da, Dc=0.0, Dx=Dx, **kw)
            rho, Gr, Gi, _ = M.response(M.ARCHS["5L"], x, f, g_transit=0.0)
            e5 = max(e5, abs(rho[1, 0] - r_mc) / abs(r_mc), np.max(np.abs(Gr - Gr_mc)) / np.max(np.abs(Gr_mc)),
                     np.max(np.abs(Gi - Gi_mc)) / np.max(np.abs(Gi_mc)))
        for x in M.sample_controls(M.ARCHS["4L"], 20, rng):
            O, D = x
            H4, c4 = MC.operators4(O, Drf=-D, Dc=0.0, g2=P.gamma2, g_ryd=P.gamma_ryd[:2])
            r_mc = nl.steady_state(nl.liouvillian(H4, c4)).rho[1, 0]
            r = M.steady(M.ARCHS["4L"], x, g_transit=0.0)[0][1, 0]
            e4 = max(e4, abs(r - r_mc) / abs(r_mc))
        line("5L == mc-raqr-5level operators5/transfer5 (ARC decay, transit off), 20 random points", "identical",
             f"max rel diff {e5:.1e}", "MATCH" if e5 < 1e-9 else "MISMATCH", "rho21 and Re/Im gains at DC, 10 kHz, 1 MHz, 10 MHz")
        line("4L == mc-raqr-5level operators4 (ARC decay, transit off), 20 random points", "identical", f"max rel diff {e4:.1e}",
             "MATCH" if e4 < 1e-9 else "MISMATCH")
    # nesting: 6La with the dressing field off == 5L; continuity for a tiny dressing field (with / without transit)
    for gt, tag in ((0.0, "transit off"), (P.gamma_transit, "transit on")):
        dd = {0.0: 0.0, 10.0: 0.0, 1e3: 0.0}
        for x in M.sample_controls(M.ARCHS["5L"], 20, rng):
            r5 = M.metrics(M.ARCHS["5L"], x, g_transit=gt)
            for Ob in dd:
                r6 = M.metrics(M.ARCHS["6La"], np.concatenate([x, [2 * np.pi * Ob, 0.0]]), g_transit=gt)
                dd[Ob] = max(dd[Ob], np.max(np.abs(r6["H"] - r5["H"])) / np.max(np.abs(r5["H"])))
        line(f"6La with Omega_b = 0 reduces to 5L ({tag})", "identical", f"max rel diff {dd[0.0]:.1e}",
             "MATCH" if dd[0.0] < 1e-7 else "MISMATCH")
        line(f"6La continuity, Omega_b/2pi = 10 Hz ({tag})", "-> 5L", f"max rel diff {dd[10.0]:.1e}",
             "MATCH" if dd[10.0] < 1e-3 else "MISMATCH", "continuous because every Rydberg level decays")
        line(f"6La, Omega_b/2pi = 1 kHz ({tag})", "-", f"max rel diff {dd[1e3]:.1e}", "INFO",
             "kHz dressing competes with kHz Rydberg decay" if gt == 0 else "transit (171 kHz) dominates the kHz scale")
    e = 0.0
    for x in M.sample_controls(M.ARCHS["4L"], 20, rng):
        h4 = M.metrics(M.ARCHS["4L"], x)["H"]
        h5 = M.metrics(M.ARCHS["5Lc"], np.concatenate([x, [0.0, 0.0]]))["H"]
        h6 = M.metrics(M.ARCHS["6Lc"], np.concatenate([x, [0.0, 0.0, 0.0, 0.0]]))["H"]
        e = max(e, np.max(np.abs(h5 - h4)) / np.max(np.abs(h4)), np.max(np.abs(h6 - h4)) / np.max(np.abs(h4)))
    line("6Lc and 5Lc with dressings off reduce to 4L (transit on)", "identical", f"max rel diff {e:.1e}", "MATCH" if e < 1e-7 else "MISMATCH")
    x = np.array([6, 20, 10, 0]) * MHz
    for gt, tag in ((0.0, "transit off"), (P.gamma_transit, "transit on")):
        m = M.metrics(M.ARCHS["5L"], x, g_transit=gt)
        print(f"   Rydberg population at the MC-RAQR large baseline (Oa, Da, Oy) = (6, 20, 10) MHz [{tag}]: {m['ryd_pop']:.3f}")


# --------------------------------------------------------------------------- #
N_SAMPLES = {"4L": 600, "5L": 2500, "6La": 4000, "6Lb": 4000, "5Lc": 2500, "6Lc": 4000}
# main = transit (physical: transit relaxation + 1-cm cell); notransit = paper-like (no transit, 10-cm cell of MC-RAQR)
VARIANTS = {"transit": dict(g_transit=P.gamma_transit, L=P.L_phys), "notransit": dict(g_transit=0.0, L=P.L)}
B_LIST = [0.5e6, 1e6, 2e6, 5e6, 10e6, 20e6]


def screen(variants=tuple(VARIANTS)):
    print("\n== Random screening (same cell, lasers, ARC decays, read-out, MW limits) ==")
    print(f"   MW Rabi in [0.1, {P.OMEGA_MW_MAX / MHz:.0f}] MHz (log-uniform), |Delta| <= {P.DELTA_MW_MAX / MHz:.0f} MHz; read-out {P.readout}")
    for var in variants:
        out = {}
        for name, arch in M.ARCHS.items():
            X = M.sample_controls(arch, N_SAMPLES[name], np.random.default_rng(SEED))
            t0 = time.time()
            R, K = [], []
            for x in X:
                m = M.metrics(arch, x, **VARIANTS[var])
                R.append((m["kappa_E"], m["B_flat"], m["B_3dB"], m["peak_dB"], m["ryd_pop"], m["transmission"]))
                K.append(m["kE_f"].astype(np.float32))
            out.update({f"{name}_X": X, f"{name}_R": np.array(R), f"{name}_K": np.array(K)})
            print(f"   [{var}] {name}: {len(X)} points in {time.time() - t0:.0f} s")
        np.savez_compressed(os.path.join(OUT, f"screen_{var}.npz"), **out)


def _load(var):
    d = np.load(os.path.join(OUT, f"screen_{var}.npz"))
    return {k: dict(X=d[f"{k}_X"], R=d[f"{k}_R"], K=d[f"{k}_K"]) for k in M.ARCHS}


def _cap_table(res, E):
    """best capacity per architecture and bandwidth: {arch: [(C, index), ...]}"""
    tab = {}
    for k, r in res.items():
        row = []
        for B in B_LIST:
            C = np.array([M.capacity(kf, B, E) for kf in r["K"]])
            i = int(np.argmax(C))
            row.append((C[i], i))
        tab[k] = row
    return tab


def _r(a, b):
    return a / b if b > 0 else float("nan")


def compare(variants=tuple(VARIANTS)):
    print("\n== Comparison of the architectures (best of the random screening) ==")
    for var in variants:
        res = _load(var)
        v = VARIANTS[var]
        print(f"\n   --- physics variant: {var} (gamma_transit/2pi = {v['g_transit'] / (2 * np.pi) / 1e3:.0f} kHz, L = {v['L'] * 100:g} cm) ---")
        print("   best DC kappa_E (m/V) with flat (+-3 dB) band >= target")
        print("   target    " + "  ".join(f"{k:>10s}" for k in M.ARCHS))
        for t in B_LIST:
            vals = []
            for k in M.ARCHS:
                R = res[k]["R"]
                ok = np.where(R[:, 1] >= t)[0]
                vals.append(f"{R[ok, 0].max():10.3e}" if ok.size else f"{'-':>10s}")
            print(f"   {t / 1e6:5.1f} MHz " + "  ".join(vals))
        for E in P.E_sig:
            tab = _cap_table(res, E)
            print(f"   shot-noise-limited capacity (Mbit/s), signal field E = {E * 1e3:g} mV/m, best operating point per B")
            print("   B         " + "  ".join(f"{k:>10s}" for k in M.ARCHS) + "   6La/5L 6Lb/5L 6Lc/4L 5Lc/4L")
            for j, B in enumerate(B_LIST):
                c = {k: tab[k][j][0] / 1e6 for k in M.ARCHS}
                print(f"   {B / 1e6:5.1f} MHz " + "  ".join(f"{c[k]:10.3f}" for k in M.ARCHS) +
                      f"   {_r(c['6La'], c['5L']):6.2f} {_r(c['6Lb'], c['5L']):6.2f} {_r(c['6Lc'], c['4L']):6.2f} {_r(c['5Lc'], c['4L']):6.2f}")
        res_fig = res
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        for k, st in zip(M.ARCHS, ("k-", "b-", "r-", "m-", "g-", "c-")):
            R = res_fig[k]["R"]
            B = np.minimum(R[:, 1], P.F_GRID[-1])
            ax[0].loglog(B, R[:, 0], st[0] + ".", ms=1.5, alpha=0.2)
            idx = M.pareto(R[:, 0], B)
            ax[0].loglog(B[idx], R[idx, 0], st, lw=1.6, label=M.ARCHS[k].label)
            tab = _cap_table({k: res_fig[k]}, P.E_sig[0])[k]
            ax[1].semilogx(np.array(B_LIST) / 1e6, [c / 1e6 for c, _ in tab], st + "o", label=k)
        ax[0].set_xlabel("flat (+-3 dB) bandwidth (Hz)"); ax[0].set_ylabel("DC kappa_E (m/V)"); ax[0].legend(fontsize=6)
        ax[1].set_xlabel("signal bandwidth B (MHz)"); ax[1].set_ylabel(f"capacity at E = {P.E_sig[0] * 1e3:g} mV/m (Mbit/s)")
        ax[1].legend(fontsize=7)
        fig.suptitle(f"physics variant: {var}", fontsize=9)
        save(fig, f"compare_{var}.png")


# nesting: child = parent + extra MW steps appended at the top of the ladder
NEST = {"5L": "6La", "4L": "5Lc", "5Lc": "6Lc"}
B_OPT = (1e6, 5e6, 20e6)


def _optimize(arch, B, E, kwv, starts, maxfev):
    from scipy.optimize import minimize
    lo, hi = np.log(1e-4 * MHz), np.log(P.OMEGA_MW_MAX)      # Rabi may go to 100 Hz (extra field ~ off)

    def to_x(u):
        x = np.array(u, dtype=float)
        x[0::2] = np.exp(np.clip(x[0::2], lo, hi))
        x[1::2] = np.clip(x[1::2], -P.DELTA_MW_MAX, P.DELTA_MW_MAX)
        return x

    def obj(u):
        return -M.capacity(M.metrics(arch, to_x(u), **kwv)["kE_f"], B, E) / 1e6

    best = (np.inf, None)
    for x0 in starts:
        u0 = np.array(x0, dtype=float)
        u0[0::2] = np.log(np.maximum(u0[0::2], 1e-4 * MHz))
        r = minimize(obj, u0, method="Nelder-Mead", options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-4))
        if r.fun < best[0]:
            best = (r.fun, to_x(r.x))
    return -best[0], best[1]


def _project_parents(cur, B, E, kwv):
    """Final nesting pass: every parent is also evaluated at its child's optimum with the extra controls dropped,
    so that a point found only in the larger space is never counted as a gain of the extra level."""
    for _ in range(2):
        for par, ch in NEST.items():
            n = 2 * len(M.ARCHS[par].mw_steps)
            x = np.asarray(cur[ch][1])[:n]
            C = M.capacity(M.metrics(M.ARCHS[par], x, **kwv)["kE_f"], B, E) / 1e6
            if C > cur[par][0]:
                cur[par] = (C, x)


def nestfix(variants=None):
    """Apply the final nesting pass to the saved optima (results/ladder6/optimum_*.npy) and reprint the ratios."""
    E = P.E_sig[0]
    sets = None
    for var in (variants or ("transit", "notransit", "fit_mc", "fit_harn")):
        fn = os.path.join(OUT, f"optimum_{var}.npy")
        if not os.path.exists(fn):
            continue
        opt = np.load(fn, allow_pickle=True).item()
        ctx = None
        if var.startswith("fit_"):
            sets = sets or _fit_sets()
            ctx = _use(var, sets)
            ctx.__enter__()
        try:
            print(f"\n== Final nesting pass on the saved optima (variant {var}) ==")
            for B in sorted(opt):
                before = {k: v[0] for k, v in opt[B].items()}
                _project_parents(opt[B], B, E, VARIANTS[var])
                c = {k: opt[B][k][0] for k in M.ARCHS}
                ch = ", ".join(f"{k} {before[k]:.3f}->{c[k]:.3f}" for k in M.ARCHS if c[k] > before[k] + 1e-9) or "none"
                print(f"   B = {B / 1e6:4.0f} MHz: raised parents: {ch}")
                print(f"     5L/4L = {_r(c['5L'], c['4L']):.2f} | 6La/5L = {_r(c['6La'], c['5L']):.3f}, 6Lb/5L = {_r(c['6Lb'], c['5L']):.2f} | "
                      f"5Lc/4L = {_r(c['5Lc'], c['4L']):.3f}, 6Lc/5Lc = {_r(c['6Lc'], c['5Lc']):.3f} | best 6-level / best other = "
                      f"{_r(max(c['6La'], c['6Lb'], c['6Lc']), max(c['4L'], c['5L'], c['5Lc'])):.3f}")
            np.save(fn, opt, allow_pickle=True)
        finally:
            if ctx is not None:
                ctx.__exit__(None, None, None)


def refine(var="transit", E=None, n_start=2, maxfev=300, rounds=2):
    """Local optimisation of the capacity, nesting-consistent.
    Round 1: Nelder-Mead from the n_start best random points of each architecture.
    Round 2+: each architecture is restarted also from its parent's optimum (extra field ~ off) and from its
    child's optimum projected onto its own controls, so that C*(child) >= C*(parent) holds by construction and
    a better point found in a larger space is also offered to the smaller one."""
    E = P.E_sig[0] if E is None else E
    res = _load(var)
    kwv = VARIANTS[var]
    print(f"\n== Nesting-consistent optimisation of the capacity (variant {var}, E = {E * 1e3:g} mV/m, "
          f"{n_start} random starts, {maxfev} evaluations per start, {rounds} rounds) ==")
    parent = {c: p for p, c in NEST.items()}
    opt = {}
    for B in B_OPT:
        cur = {}
        for rnd in range(rounds):
            for k, arch in M.ARCHS.items():
                if rnd == 0:
                    C0 = np.array([M.capacity(kf, B, E) for kf in res[k]["K"]])
                    starts = list(res[k]["X"][np.argsort(-C0)[:n_start]])
                else:
                    starts = [cur[k][1]]
                    if k in parent:
                        starts.append(np.concatenate([cur[parent[k]][1], [1e-4 * MHz, 0.0]]))
                    if k in NEST:
                        starts.append(cur[NEST[k]][1][:2 * len(arch.mw_steps)])
                C, x = _optimize(arch, B, E, kwv, starts, maxfev)
                if k not in cur or C > cur[k][0]:
                    cur[k] = (C, x)
        _project_parents(cur, B, E, kwv)
        opt[B] = cur
        for k, arch in M.ARCHS.items():
            C, x = cur[k]
            print(f"   B = {B / 1e6:4.0f} MHz  {k:4s} C* = {C:8.3f} Mbit/s; controls (MHz) "
                  + " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(arch.controls(), x)))
    print("   optimum-to-optimum ratios (child/parent = gain of the extra level(s)):")
    for B in B_OPT:
        c = {k: opt[B][k][0] for k in M.ARCHS}
        print(f"     B = {B / 1e6:4.0f} MHz: 5L/4L = {_r(c['5L'], c['4L']):.2f} | 6La/5L = {_r(c['6La'], c['5L']):.3f}, "
              f"6Lb/5L = {_r(c['6Lb'], c['5L']):.2f} | 5Lc/4L = {_r(c['5Lc'], c['4L']):.3f}, 6Lc/5Lc = {_r(c['6Lc'], c['5Lc']):.3f}, "
              f"6Lc/4L = {_r(c['6Lc'], c['4L']):.3f} | best 6-level / best other = "
              f"{_r(max(c['6La'], c['6Lb'], c['6Lc']), max(c['4L'], c['5L'], c['5Lc'])):.3f}")
    np.save(os.path.join(OUT, f"optimum_{var}.npy"), {B: {k: (v[0], v[1]) for k, v in d.items()} for B, d in opt.items()},
            allow_pickle=True)
    return opt


def doppler(var="transit"):
    """Robustness check (OPEN_ISSUES L1): capacity of every architecture at its Doppler-free optimum,
    re-evaluated with a thermal velocity average (290 K, counter-propagating probe/coupling, 1467 classes,
    converged to 1e-5).  The optima are NOT re-optimised with Doppler (too expensive), so the result is a lower
    bound for each architecture."""
    opt = np.load(os.path.join(OUT, f"optimum_{var}.npy"), allow_pickle=True).item()
    kwv = dict(VARIANTS[var])
    L = kwv.pop("L")
    E = P.E_sig[0]
    print(f"\n== Doppler check at the Doppler-free optima (variant {var}, E = {E * 1e3:g} mV/m) ==")
    out = {}
    for B in sorted(opt):
        c = {}
        for k, arch in M.ARCHS.items():
            C0, x = opt[B][k]
            # best of the architecture's optima for all bandwidths (the Doppler optimum may move)
            cands = [opt[b][k][1] for b in sorted(opt)]
            best = (-1.0, None, None)
            for xx in cands:
                kf, T = M.kE_f_doppler(arch, xx, L=L, **kwv)
                Cd = M.capacity(kf, B, E) / 1e6
                if Cd > best[0]:
                    best = (Cd, xx, T)
            c[k] = best[0]
            print(f"   B = {B / 1e6:4.0f} MHz  {k:4s}: no Doppler {C0:8.3f} -> Doppler {best[0]:8.3f} Mbit/s "
                  f"(probe field transmission {best[2]:.2f})")
        out[B] = c
        print(f"     ratios with Doppler: 5L/4L = {_r(c['5L'], c['4L']):.2f}, 6La/5L = {_r(c['6La'], c['5L']):.2f}, "
              f"6Lb/5L = {_r(c['6Lb'], c['5L']):.2f}, 6Lc/4L = {_r(c['6Lc'], c['4L']):.2f}, "
              f"best 6-level / best other = {_r(max(c['6La'], c['6Lb'], c['6Lc']), max(c['4L'], c['5L'], c['5Lc'])):.2f}")
    return out


# --------------------------------------------------------------------------- #
# Dual-band 6-level receiver (feasibility of the proposed direction)
# --------------------------------------------------------------------------- #
ARCH_4LB = M.Arch("4LB", 4, (1, 1, 1), ("signal",), (P.mu12, None, P.mu56),
                  "4-level for band B: coupling to 48S, LO on 48S-48P1/2 (34.93 GHz)")
G_RYD_4LB = (P.gamma_ryd[2], P.gamma_ryd[3])


BANDS = {"low": lambda B: (0.0, B), "high": lambda B: (B, 2 * B)}
N_PHASE = 16


def _band_caps(k_phase, band, B, E):
    """Capacity (bit/s) for every optical LO phase of the grid, signal in IF band 'low' [0,B] or 'high' [B,2B]."""
    f1, f2 = BANDS[band](B)
    if f1 == 0:
        return np.array([M.capacity(k, B, E) for k in k_phase])
    return np.array([M.capacity_band(k, f1, f2, E) for k in k_phase])


def _nm(obj, starts, maxfev):
    """Nelder-Mead on log-Rabi / detuning coordinates (same bounds as _optimize); returns (max, x)."""
    from scipy.optimize import minimize
    lo, hi = np.log(1e-4 * MHz), np.log(P.OMEGA_MW_MAX)

    def to_x(u):
        x = np.array(u, dtype=float)
        x[0::2] = np.exp(np.clip(x[0::2], lo, hi))
        x[1::2] = np.clip(x[1::2], -P.DELTA_MW_MAX, P.DELTA_MW_MAX)
        return x

    best = (np.inf, None)
    for x0 in starts:
        u0 = np.array(x0, dtype=float)
        u0[0::2] = np.log(np.maximum(u0[0::2], 1e-4 * MHz))
        r = minimize(lambda u: -obj(to_x(u)), u0, method="Nelder-Mead",
                     options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-6))
        if r.fun < best[0]:
            best = (r.fun, to_x(r.x))
    return -best[0], best[1]


def dualband(var="transit", n_rand=300, maxfev=600, seed=3):
    """Feasibility of the dual-band 6-level receiver (band A 6.945 GHz + band B 34.93 GHz in ONE cell, one probe,
    one detector, disjoint IF bands) against two separate 4-level receivers (4L for band A, 4LB for band B).
    Fairness: every receiver (single- or dual-band) may choose its optical LO phase and its IF band (low/high).
    Objectives for 6Ld: 'sum' = C_A + C_B;  'fair' = min(C_A / C*_A, C_B / C*_B) with C* the single-band optima
    in the same IF band (equal-share point of the capacity region)."""
    E = P.E_sig[0]
    kwv = dict(VARIANTS[var])
    L = kwv.pop("L")
    kwB = dict(kwv, g_ryd=G_RYD_4LB)
    rng = np.random.default_rng(seed)
    print(f"\n== Dual-band 6-level receiver (variant {var}, E = {E * 1e3:g} mV/m per band, L = {L * 100:g} cm) ==")
    print("   band A: 47D5/2-48P3/2 (6.945 GHz, LO_A); AUX 48P3/2-48S1/2 (O_45); band B: 48S1/2-48P1/2 (34.93 GHz, LO_B)")
    print("   baselines: 4L (band A only), 4LB = 6S-6P-48S-48P1/2 (band B only); each optimised over controls, optical"
          " LO phase and IF band")
    single = {"A": (M.ARCHS["4L"], 2, P.mu34, kwv), "B": (ARCH_4LB, 2, P.mu56, kwB)}
    out = {}
    for B in (1e6, 5e6):
        ref, xref = {}, {}
        for band_id, (arch, step, mu, kw) in single.items():
            X = M.sample_controls(arch, n_rand, rng)
            for ifb in BANDS:
                def obj(x, arch=arch, step=step, mu=mu, kw=kw, ifb=ifb):
                    k, = M.phase_gains(arch, x, (step,), (mu,), L=L, n_phase=N_PHASE, **kw)
                    return _band_caps(k, ifb, B, E).max() / 1e6
                C0 = np.array([obj(x) for x in X])
                ref[band_id, ifb], xref[band_id, ifb] = _nm(obj, list(X[np.argsort(-C0)[:3]]), maxfev)
        print(f"   B = {B / 1e6:g} MHz per band, single-band optima C* (Mbit/s):")
        for (band_id, ifb), C in ref.items():
            arch = single[band_id][0]
            print(f"     {arch.name:4s} band {band_id}, IF {ifb:4s}: C* = {C:7.3f}; controls (MHz) "
                  + " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(arch.controls(), xref[band_id, ifb])))

        def dual_eval(x):
            a, b = M.dual_gains(x, L=L, n_phase=N_PHASE, **kwv)
            res = []
            for ia, ib in (("low", "high"), ("high", "low")):
                ca, cb = _band_caps(a, ia, B, E) / 1e6, _band_caps(b, ib, B, E) / 1e6
                res.append((ia, ib, ca, cb, ca / ref["A", ia], cb / ref["B", ib]))
            return res

        def score(x, kind):
            best = (-1.0, None)
            for ia, ib, ca, cb, ra, rb in dual_eval(x):
                v = ca + cb if kind == "sum" else np.minimum(ra, rb)
                i = int(np.argmax(v))
                if v[i] > best[0]:
                    best = (float(v[i]), (ia, ib, ca[i], cb[i], ra[i], rb[i], i))
            return best

        Xd = M.sample_controls(M.DUAL, n_rand, rng)
        out[B] = {}
        for kind in ("sum", "fair"):
            S0 = np.array([score(x, kind)[0] for x in Xd])
            seeds = list(Xd[np.argsort(-S0)[:2]])
            for ia, ib in (("low", "high"), ("high", "low")):
                xa, xb = xref["A", ia], xref["B", ib]
                seeds.append(np.array([xa[0], xa[1], 1e-4 * MHz, 0.0, xb[0], xb[1]]))
            _, xd = _nm(lambda x: score(x, kind)[0], seeds, maxfev)
            v, (ia, ib, ca, cb, ra, rb, i) = score(xd, kind)
            rho, _, _ = M.steady(M.DUAL, xd, **kwv)
            T = float(np.exp(-0.5 * M.KP * L * (M.C_CHI * rho[1, 0]).imag))
            two_full = ref["A", ia] + ref["B", ib]
            # same total probe power split over two cells: photon flux / 2  <=>  E -> E / sqrt(2)
            kA, = M.phase_gains(M.ARCHS["4L"], xref["A", ia], (2,), (P.mu34,), L=L, n_phase=N_PHASE, **kwv)
            kB, = M.phase_gains(ARCH_4LB, xref["B", ib], (2,), (P.mu56,), L=L, n_phase=N_PHASE, **kwB)
            two_half = (_band_caps(kA, ia, B, E / np.sqrt(2)).max() + _band_caps(kB, ib, B, E / np.sqrt(2)).max()) / 1e6
            print(f"     6Ld objective '{kind}': C_A = {ca:7.3f} (IF {ia}, {ra:.2f} x C*_A), C_B = {cb:7.3f} (IF {ib}, "
                  f"{rb:.2f} x C*_B), sum = {ca + cb:7.3f} Mbit/s; optical LO phase {180 * i / N_PHASE:.1f} deg, "
                  f"probe field transmission {T:.2f}")
            print("        controls (MHz) " + " ".join(f"{n}={v / MHz:.3g}" for n, v in zip(M.DUAL.controls(), xd)))
            print(f"        sum / (two full-power cells {two_full:.3f}) = {_r(ca + cb, two_full):.2f}; "
                  f"sum / (two half-power cells {two_half:.3f}) = {_r(ca + cb, two_half):.2f}")
            out[B][kind] = dict(CA=ca, CB=cb, rA=ra, rB=rb, x=xd, IF=(ia, ib), two_full=two_full, two_half=two_half)
        out[B]["ref"] = {k: (ref[k], xref[k]) for k in ref}
    np.save(os.path.join(OUT, f"dualband_{var}.npy"), out, allow_pickle=True)
    return out


# --------------------------------------------------------------------------- #
# Fit track (approved by the user 2026-12-11): the architecture comparison re-run on the parameter sets fitted
# to each paper (mc-raqr-5level `run_figs fit`, harnessing-4level `run_figs fit`).
# --------------------------------------------------------------------------- #
WT = os.path.abspath(os.path.join(OUT, "..", "..", ".."))


def _fit_sets():
    from dataclasses import replace  # noqa: F401  (used by _use)
    mc = np.load(os.path.join(WT, "mc-raqr-5level", "results", "mcraqr", "fit_params.npy"), allow_pickle=True).item()
    hr = np.load(os.path.join(WT, "harnessing-4level", "results", "harnessing", "fit_params.npy"), allow_pickle=True).item()
    ea0_H = 1.6e-19 * 5.2e-11                       # e and a0 as printed in the Harnessing paper
    Op_H = 2 * np.pi * 8e6
    lam_H = 852e-9
    return {
        "fit_mc": dict(
            kw=dict(g_transit=0.0, L=P.L, Dc=float(mc["Delta_c"])),
            C=M.C_CHI, KP=M.KP, phi=P.photon_flux, mu=None,
            note=f"MC-RAQR set: paper-like variant + Delta_c/2pi = {mc['Delta_c'] / MHz:.2f} MHz fitted to Figs. 7/8"),
        "fit_harn": dict(
            kw=dict(g_transit=0.0, L=1e-2 * float(hr["od_scale"]), Op=Op_H, Oc=2 * np.pi * 1e6, g2=2 * np.pi * 5.2e6,
                    g_ryd=(2 * np.pi * 3.9e3, 2 * np.pi * 1.7e3, P.gamma_ryd[2], P.gamma_ryd[3]), ryd_to="cascade"),
            C=-2 * P.N0 * (2.5 * ea0_H) ** 2 / (P.eps0 * P.hbar * Op_H), KP=2 * np.pi / lam_H,
            phi=20.7e-6 / (6.62607015e-34 * P.c / lam_H),
            mu=(2.5 * ea0_H, None, 1443.459 * ea0_H, 1041.24 * P.E_A0, 764.52 * P.E_A0),
            note=f"Harnessing set: Omega_p 8, Omega_c 1 MHz, gamma 5.2 MHz/3.9 kHz/1.7 kHz (cascade), mu12 2.5 e a0, "
                 f"P_in 20.7 uW, pi chain (48P-48S 1041, 48S-48P1/2 765 e a0, ARC), L x N0 scaled by "
                 f"s = {hr['od_scale']:.3f} fitted to Fig. 6(a) (L_eff = {1e3 * hr['od_scale'] * 1e-2:.2f} mm)"),
    }


class _use:
    """Temporarily switch the model to a fitted parameter set (constants read at call time)."""

    def __init__(self, var, sets):
        self.var, self.s = var, sets[var]

    def __enter__(self):
        from dataclasses import replace
        self.old = (M.C_CHI, M.KP, P.photon_flux, dict(M.ARCHS))
        M.C_CHI, M.KP, P.photon_flux = self.s["C"], self.s["KP"], self.s["phi"]
        if self.s["mu"] is not None:
            for k, a in list(M.ARCHS.items()):
                M.ARCHS[k] = replace(a, mu=tuple(self.s["mu"][:len(a.mu)]))
        VARIANTS[self.var] = self.s["kw"]
        return self

    def __exit__(self, *exc):
        M.C_CHI, M.KP, P.photon_flux, archs = self.old
        M.ARCHS.clear(); M.ARCHS.update(archs)
        return False


def fitsets(names=("fit_mc", "fit_harn")):
    sets = _fit_sets()
    for var in names:
        print(f"\n######## fitted parameter set '{var}': {sets[var]['note']} ########")
        with _use(var, sets):
            screen((var,))
            compare((var,))
            refine(var)


PARTS = dict(levels=levels, check=check, screen=screen, compare=compare, refine=refine,
             refine_paperlike=lambda: refine("notransit"), doppler=doppler,
             dualband=dualband, fitsets=fitsets, nestfix=nestfix)

if __name__ == "__main__":
    for s in (sys.argv[1:] or list(PARTS)):
        PARTS[s]()
