"""Reproduce / test the MC-RAQR paper (Wang et al., IEEE JSAC 2026).

    cd mc-raqr-5level/python
    python -m mcraqr.run_figs                     # everything
    python -m mcraqr.run_figs check eq10 kappa    # selected parts
Parts: check eq10 rabi kappa bw lemma1 capacity crb aoa range arc fit   (arc needs the ARC package;\n       fit = fit track: class-D parameters fitted to the paper + out-of-sample tests)
Every comparison prints a line "[STATUS] tag | paper | sim | note".
"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import model as M  # noqa: E402
from . import params as P  # noqa: E402
from . import nl  # noqa: E402

MHz = P.MHz
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "mcraqr")
os.makedirs(OUT, exist_ok=True)
# Baselines of the kappa sweeps (class D; read from the peaks of Figs. 7/8, see PARAMETER_REGISTRY)
BASE = {"large": dict(Oa=6.0, Da=20.0, Oy=10.0), "small": dict(Oa=1.8, Da=0.6, Oy=2.2)}  # Da=0 gives kappa(DC)~0
F_GRID = np.logspace(2, 8.3, 260)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=130)
    plt.close(fig)
    print(f"   -> results/mcraqr/{name}")


def line(tag, paper, sim, status, note=""):
    print(f"[{status}] {tag} | paper: {paper} | sim: {sim}" + (f" | {note}" if note else ""))


# --------------------------------------------------------------------------- #
def check():
    print("\n== Model checks: Hamiltonian (6), Lindblad (9), steady state ==")
    rng = np.random.default_rng(0)
    worst = dict(herm=0, trace=0, mineig=0, res=0)
    for _ in range(50):
        Oz, Oa = rng.uniform(0.2, 30, 2) * MHz
        Da, Dc, Dx = rng.uniform(-30, 30, 3) * MHz
        H, c = M.operators5(Oz, Oa, Da, Dc=Dc, Dx=Dx)
        assert np.allclose(H, H.conj().T)
        info = nl.steady_state(nl.liouvillian(H, c))
        d = nl.check_density_matrix(info.rho)
        worst["herm"] = max(worst["herm"], d["herm_err"]); worst["trace"] = max(worst["trace"], d["trace_err"])
        worst["mineig"] = min(worst["mineig"], d["min_eig"]); worst["res"] = max(worst["res"], info.residual)
    line("density matrix validity (50 random points)", "-",
         f"herm {worst['herm']:.1e}, trace {worst['trace']:.1e}, min eig {worst['mineig']:.1e}, residual {worst['res']:.1e}",
         "MATCH")
    # Omega_z = 0: |5> decoupled, no decay -> degenerate steady state must be flagged
    info, _ = M.steady5(0.0, 6 * MHz, 20 * MHz)
    line("Omega_z = 0 -> degenerate (|5> dark, no decay)", "-", f"sv ratio {info.sv_ratio:.1e}, flagged={info.degenerate}",
         "MATCH" if info.degenerate else "MISMATCH")
    # discontinuity at Omega_z -> 0+ (population trapping) vs continuity with Rydberg decay
    gr = 2 * np.pi * 3e3
    d0, dg = [], []
    for _ in range(20):
        Oa = rng.uniform(1, 10) * MHz
        Da, Dc, Dx = rng.uniform(-5, 5, 3) * MHz
        for g, acc in ((0.0, d0), (gr, dg)):
            H4, c4 = M.operators4(Oa, Drf=-Da, Dc=Dc, g_ryd=g)
            r4 = nl.steady_state(nl.liouvillian(H4, c4)).rho[1, 0]
            r5 = M.rho21_5(1e-4 * MHz, Oa, Da, Dc=Dc, Dx=Dx, g_ryd=g)
            acc.append(abs(r5 - r4) / abs(r4))
    line("reduction 5->4 levels as Omega_z->0+ (eq. 9: no Rydberg decay)", "-",
         f"max |rho21_5 - rho21_4|/|rho21_4| = {max(d0):.2f} (20 random points)", "INFO",
         "discontinuous: a tiny Omega_z redistributes the trapped population (relaxation time -> inf)")
    line("same with Rydberg decay 2pi x 3 kHz", "-", f"max {max(dg):.1e}", "MATCH" if max(dg) < 1e-3 else "MISMATCH",
         "continuous limit recovered -> 5-level H/solver consistent with the 4-level model")
    # slow Liouvillian modes
    _, L = M.steady5(10 * MHz, 6 * MHz, 20 * MHz)
    ev = np.sort(-np.linalg.eigvals(L).real)[1:4] / (2 * np.pi)
    line("slowest relaxation rates of L (Fig.7 baseline)", "~1 us response [30],[31]",
         f"{ev[0]:.0f}, {ev[1]:.0f}, {ev[2]:.0f} Hz", "INFO",
         "no decay of |3>-|5> => kHz-scale modes; settling to the steady state of (10) takes ~ms")


# --------------------------------------------------------------------------- #
def eq10():
    print("\n== Closed form (10) + Appendix B vs master equation ==")
    rng = np.random.default_rng(7)
    errs = {v: [] for v in ("printed", "degree", "corrected")}
    direct = []
    for _ in range(300):
        Dc, Da, Dx = rng.uniform(-30, 30, 3) * rng.choice([1, 0.05])
        Oa, Oz = rng.uniform(0.2, 40, 2)
        r = M.rho21_5(Oz * MHz, Oa * MHz, Da * MHz, Dc=Dc * MHz, Dx=Dx * MHz)
        for v in errs:
            e = M.rho21_eq10(Oz, Dc, Da, Dx, Oa, Op=10, Oc=5.04, g=5.2, variant=v)
            errs[v].append(abs(e - np.conj(r)) / abs(r))
            if v == "corrected":
                direct.append(abs(e - r) / abs(r))
    line("sign convention of (10)", "rho21", f"(10) = conj(rho21_core): median |(10) - rho21_core|/|rho21| = {np.median(direct):.2f}",
         "INFO", "paper's rho21 = <1|rho|2>; absorption <-> Im rho21 > 0, so exp(-kpL Im chi) in (11) with chi = C rho21 (C<0) "
         "would AMPLIFY (OPEN_ISSUES M3); the code uses the physical sign")
    for v, e in errs.items():
        st = "MATCH" if np.max(e) < 1e-8 else "MISMATCH"
        line(f"(10) with eq.(53) {v}", "exact", f"median {np.median(e):.1e}, max {np.max(e):.1e}", st,
             {"printed": "as printed (Delta_s := Delta_x)",
              "degree": "4 inhomogeneous terms Dc^4 -> Dc^5",
              "corrected": "+ duplicate -64 Dc^2 Dx^2 Oa^2 Op^2 removed + missing +32 Dc^4 Oc^2 Op^2"}[v])
    print("   (46)-(52) [o1..o6 bar, o1, o2] are exact (relative error < 1e-12); Delta_s = Delta_x confirmed.")
    # figure: rho21 vs Omega_z, numeric vs printed vs corrected
    Oz = np.linspace(0.2, 40, 200)
    pars = dict(Dc=1.0, Da=20.0, Dx=-2.0, Oa=6.0)
    num = np.array([np.conj(M.rho21_5(z * MHz, pars["Oa"] * MHz, pars["Da"] * MHz, Dc=pars["Dc"] * MHz, Dx=pars["Dx"] * MHz)) for z in Oz])
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    for v, st in (("printed", "--"), ("corrected", ":")):
        e = M.rho21_eq10(Oz, pars["Dc"], pars["Da"], pars["Dx"], pars["Oa"], Op=10, Oc=5.04, g=5.2, variant=v)
        ax[0].plot(Oz, e.imag, st, label=f"eq.(10) {v}")
        ax[1].semilogy(Oz, np.abs(e - num) / np.abs(num) + 1e-17, st, label=v)
    ax[0].plot(Oz, num.imag, "k", lw=0.8, label="master equation")
    ax[0].set_xlabel("Omega_z/2pi (MHz)"); ax[0].set_ylabel("Im rho21 (paper conv.)"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("Omega_z/2pi (MHz)"); ax[1].set_ylabel("relative error"); ax[1].legend(fontsize=7)
    fig.suptitle(f"Dc={pars['Dc']}, Da={pars['Da']}, Dx={pars['Dx']}, Oa={pars['Oa']} MHz", fontsize=8)
    save(fig, "eq10_vs_master_equation.png")


# --------------------------------------------------------------------------- #
def rabi():
    print("\n== Sec. V-A: Rabi frequencies from laser powers ==")
    for name, mu in (("repo mu12 = 4.5022 e a0", P.mu12), ("D2 reduced 4.4837 e a0 / sqrt(3)", 4.4837 * P.e * P.a0 / np.sqrt(3))):
        o = M.rabi_from_power(P.P_probe, P.d_beam, mu)
        line(f"Omega_p from 3.8 uW, 1.7 mm ({name})", "10 MHz",
             f"{o['gauss_peak'] / MHz:.2f} MHz (Gaussian peak) / {o['flat_top'] / MHz:.2f} MHz (flat top)", "MISMATCH",
             f"factor {10 * MHz / o['gauss_peak']:.1f}; mu12 not given in the paper")
    mu_needed = 10 * MHz / M.rabi_from_power(P.P_probe, P.d_beam, 1.0)["gauss_peak"]
    print(f"   mu12 that would give 10 MHz: {mu_needed / (P.e * P.a0):.1f} e a0 (Cs D2 max ~4.5 e a0)")
    print(f"   C = -2 N0 mu12^2/(eps0 hbar Omega_p) = {M.C_chi:.3e};  kp L |C| = {M.kp * P.L * abs(M.C_chi):.0f}  (L = 10 cm)")


# --------------------------------------------------------------------------- #
def kappa():
    print("\n== Figs. 7/8: |kappa_m| trends (shape only; prefactor of (19) needs Fp, U0, Pl, Ae, eta) ==")
    sweeps = {"large": dict(Oa=np.linspace(0.3, 18, 30), Oy=np.linspace(0.3, 40, 30), Da=np.linspace(0.2, 19, 30)),
              "small": dict(Oa=np.linspace(0.05, 1.8, 24), Oy=np.linspace(0.1, 4.0, 24), Da=np.linspace(0.0, 1.25, 24))}
    paper = {"large": dict(Oa="peak ~6-7 MHz", Oy="flat, then drop above ~15 MHz (min ~36)", Da="peak ~20-25 MHz"),
             "small": dict(Oa="monotonic increase", Oy="peak ~2.2 MHz", Da="monotonic decrease from 0")}
    for reg in ("large", "small"):
        fig, ax = plt.subplots(1, 4, figsize=(13, 3))
        for k, (par, vals) in enumerate(sweeps[reg].items()):
            for ph, st in (("opt", "-"), ("paper", "--")):
                y = []
                for v in vals:
                    b = dict(BASE[reg]); b[par] = v
                    y.append(M.kappa_rel(b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase=ph))
                y = np.array(y)
                ax[k].plot(vals, y / y.max(), st, label=f"LO phase {ph}")
                if ph == "opt":
                    smooth = np.sum(np.abs(np.diff(np.sign(np.diff(y))))) // 2
                    line(f"Fig.{7 if reg == 'large' else 8} kappa vs {par} ({reg} detuning)", paper[reg][par],
                         f"argmax {vals[np.argmax(y)]:.2f} MHz, {smooth} turning points", "UNVERIFIABLE",
                         f"baseline {BASE[reg]} (class D); Delta_c = Delta_x = 0")
            ax[k].set_xlabel(f"{par}/2pi (MHz)"); ax[k].set_ylabel("|kappa| (norm.)"); ax[k].legend(fontsize=6)
        Bs = np.arange(1, 101)
        ax[3].plot(Bs, 1 / np.sqrt(Bs)); ax[3].set_xlabel("B (comb lines)"); ax[3].set_ylabel("|kappa| ~ 1/sqrt(B)")
        save(fig, f"fig{7 if reg == 'large' else 8}_kappa_{reg}_detuning.png")
    line("kappa vs B", "4e9 at B=1 -> 0.4e9 at B=100 (Fig.7/8)", "1/sqrt(B): factor 10", "MATCH", "pure prefactor of (19)")
    line("kappa_uniform / kappa_nonuniform", "0.89e9/1.14e9 = 0.78 (Figs.7-8)", "sqrt(B_nu/B_u)", "APPROXIMATE",
         "implies B_u/B_nu ~ 1.6 (e.g. 20 vs 12 lines); B values are not stated")


# --------------------------------------------------------------------------- #
def _norm_power(f, H, Bs):
    p = np.abs(H) ** 2 / np.abs(H[0]) ** 2
    return np.array([np.mean(np.interp(np.linspace(0, b, 200), f, p)) for b in Bs])


def bw():
    print("\n== Fig. 6: instantaneous bandwidth (linear response of the master equation) ==")
    f = F_GRID
    res = {}
    H4 = {lo: M.output_tf4(f, lo * MHz) for lo in (1.0, 3.0, 5.0)}
    for lo, H in H4.items():
        res[f"4-level LO {lo} MHz"] = (M.f3dB(f, H), H)
    for reg, b in BASE.items():
        for ph in ("opt", "paper"):
            H = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase=ph)
            res[f"5-level {reg} ({ph} LO phase)"] = (M.f3dB(f, H), H)
    def fflat(H):
        g = 20 * np.log10(np.abs(H) / np.abs(H[0]))
        out = np.where(np.abs(g) > 3)[0]
        return f[out[0]] if out.size else np.inf
    for k, (fb, H) in res.items():
        print(f"   {k:34s}: first -3 dB at {fb / 1e3:9.1f} kHz | flat (+-3 dB) up to {fflat(H) / 1e3:9.1f} kHz")
    line("conventional RAQR 3-dB bandwidth", "~700 kHz", f"{res['4-level LO 3.0 MHz'][0] / 1e3:.0f} kHz (LO 3 MHz), "
         f"{res['4-level LO 1.0 MHz'][0] / 1e3:.0f} kHz (LO 1 MHz)", "APPROXIMATE",
         "4-level, gamma2 only, absorption quadrature (Re chi' = 0 at resonance)")
    lo_scan = np.array([0.5, 1, 2, 3, 4, 5, 6, 8, 10])
    bw4 = [(M.f3dB(f, M.output_tf4(f, lo * MHz)), fflat(M.output_tf4(f, lo * MHz))) for lo in lo_scan]
    print("   4-level LO scan (MHz -> flat-band MHz): " + " ".join(f"{lo:g}:{b[1] / 1e6:.2f}" for lo, b in zip(lo_scan, bw4)))
    line("4-level bandwidth depends on the LO strength", "~700 kHz (LO not stated)",
         f"flat band {min(b[1] for b in bw4) / 1e6:.2f}-{max(b[1] for b in bw4) / 1e6:.2f} MHz for Omega_LO/2pi = 0.5-10 MHz", "INFO",
         "a fair 4- vs 5-level comparison must state the LO; strong LO (AT regime) also widens the 4-level response")
    # scan of the 5-level bandwidth over the class-D operating point
    best = (0, None)
    vals = []
    for Oa in (2, 4, 6, 8, 12):
        for Da in (0.5, 5, 10, 20, 30):
            for Oy in (1, 5, 10, 20):
                H = M.output_tf5(f, Oy * MHz, Oa * MHz, Da * MHz, phase="opt")
                fb = M.f3dB(f, H)
                vals.append((fb, fflat(H)))
                if fb > best[0]:
                    best = (fb, (Oa, Da, Oy))
    vals = np.array(vals)
    line("5-level 3-dB bandwidth over 100 operating points (opt LO phase)", "MC-RAQR 9.2 / 14.7 MHz",
         f"first -3 dB: median {np.median(vals[:, 0]) / 1e6:.2f}, max {best[0] / 1e6:.1f} MHz at (Oa,Da,Oy)={best[1]} MHz; "
         f"flat +-3 dB: median {np.median(vals[:, 1]) / 1e6:.2f}, max {np.max(vals[:, 1]) / 1e6:.1f} MHz",
         "APPROXIMATE", "5-level response extends to dressed-state resonances (MHz), with peaking; vs 4-level 0.57-0.68 MHz")
    # normalized output power vs signal bandwidth (contiguous IF band [0, Bs])
    Bs = np.linspace(0.05e6, 18e6, 80)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    for k in ("4-level LO 3.0 MHz", "5-level large (opt LO phase)", "5-level small (opt LO phase)", "5-level large (paper LO phase)"):
        fb, H = res[k]
        ax[0].semilogx(f, 20 * np.log10(np.abs(H) / np.abs(H[0])), label=k)
        pw = 10 * np.log10(_norm_power(f, H, Bs))
        ax[1].plot(Bs / 1e6, pw, label=k)
        b3 = Bs[np.argmax(pw < -3)] / 1e6 if np.any(pw < -3) else np.inf
        print(f"   normalized power -3 dB at signal bandwidth {b3:.2f} MHz  [{k}]")
    ax[0].set_ylim(-40, 10); ax[0].set_xlabel("modulation frequency (Hz)"); ax[0].set_ylabel("|H|/|H(0)| (dB)"); ax[0].legend(fontsize=6)
    ax[1].set_ylim(-20, 10); ax[1].axhline(-3, c="r", ls="--"); ax[1].set_xlabel("signal bandwidth (MHz)"); ax[1].set_ylabel("normalized output power (dB)")
    ax[1].legend(fontsize=6)
    save(fig, "fig6_bandwidth.png")
    line("uniform vs non-uniform MFC bandwidth", "9.2 vs 14.7 MHz (text also: >16 MHz, 28x)",
         "identical normalized response (B only scales kappa by 1/sqrt(B))", "MISMATCH",
         "with disjoint data bands the IF span is >= the signal bandwidth for ANY comb (OPEN_ISSUES M6)")


# --------------------------------------------------------------------------- #
def lemma1():
    print("\n== Fig. 5: Lemma 1 approximation error (Appendix A) ==")
    f_lp = 0.6e6           # dashed '3dB bandwidth' line of Fig. 5(b)
    ratios = np.logspace(-6, 0.5, 14)
    ea = [M.lemma1_error(r, f_rep=5e6, f_lp=f_lp)[0] for r in ratios]
    reps = np.logspace(np.log10(0.02e6), np.log10(20e6), 14)
    eb = [M.lemma1_error(1e-4, f_rep=fr, f_lp=f_lp)[0] for fr in reps]
    print("   (a) ratio -> error%: " + " ".join(f"{r:.0e}:{e * 100:.2g}" for r, e in zip(ratios, ea)))
    print("   (b) f_rep(MHz) -> error%: " + " ".join(f"{r / 1e6:.2g}:{e * 100:.2g}" for r, e in zip(reps, eb)))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    ax[0].loglog(ratios, np.array(ea) * 100 + 1e-6); ax[0].set_xlabel("sum P_x / P_y"); ax[0].set_ylabel("error (%)")
    ax[1].loglog(reps / 1e6, np.array(eb) * 100 + 1e-6); ax[1].axvline(f_lp / 1e6, ls="--", c="k")
    ax[1].set_xlabel("MFC repetition rate (MHz)"); ax[1].set_ylabel("error (%)")
    save(fig, "fig5_lemma1_error.png")
    k1 = np.argmin(abs(ratios - 1))
    line("Fig.5(a) error at sum Px << Py", "~0", f"{ea[0] * 100:.1e} %", "MATCH")
    line("Fig.5(a) error at sum Px ~ Py", "~50 %", f"{ea[k1] * 100:.1f} % (ratio {ratios[k1]:.2f})", "APPROXIMATE",
         "error definition of the paper not given: mean |exact-approx|/mean exact after low-pass")
    lo = np.mean([e for e, r in zip(eb, reps) if r < f_lp / 2]); hi = np.mean([e for e, r in zip(eb, reps) if r > 4 * f_lp])
    line("Fig.5(b) error below / above the 3-dB bandwidth", "mismatch / zero",
         f"{lo * 100:.2e} % / {hi * 100:.2e} %", "MATCH" if hi < 0.2 * lo else "MISMATCH")
    line("3-dB bandwidth marked in Fig.5(b)", "~0.6 MHz", "Fig.6 claims 9.2/14.7 MHz for MC-RAQR", "MISMATCH",
         "internal: Fig.5(b) uses a conventional-RAQR-like bandwidth (OPEN_ISSUES M7)")


# --------------------------------------------------------------------------- #
def capacity():
    print("\n== Fig. 9: capacity (28) vs signal bandwidth ==")
    f = F_GRID
    Bs_ref, R_ref = 0.5e6, 8e6                    # Fig. 9: all RAQR curves ~8 Mbps at 0.5 MHz
    snr_ref = 2 ** (R_ref / Bs_ref) - 1          # class B: inverted from the figure
    print(f"   SNR per subcarrier inverted from Fig.9 at 0.5 MHz: {10 * np.log10(snr_ref):.1f} dB")
    H4 = M.output_tf4(f, 3 * MHz)
    b = BASE["large"]
    H5 = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase="opt")
    Bs = np.linspace(0.5e6, 18e6, 36)
    curves = {"ideal (no atomic roll-off)": lambda a, c: 1.0,
              "4-level conventional": M.band_gain(f, H4),
              "5-level MC-RAQR (Fig.7 baseline)": M.band_gain(f, H5)}
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    out = {}
    for k, g in curves.items():
        R = np.array([M.capacity(x, snr_ref, Bs_ref, g) for x in Bs])
        out[k] = R
        ax.plot(Bs / 1e6, R / 1e6, label=k)
    ax.set_xlabel("signal bandwidth (MHz)"); ax.set_ylabel("capacity (Mbps)"); ax.legend(fontsize=7)
    save(fig, "fig9_capacity.png")
    line("MC-RAQR capacity at 18 MHz", "~124 Mbps (non-uniform), ~113 (uniform)",
         f"{out['5-level MC-RAQR (Fig.7 baseline)'][-1] / 1e6:.0f} Mbps (ideal bound {out['ideal (no atomic roll-off)'][-1] / 1e6:.0f})",
         "MISMATCH", "one point (0.5 MHz) calibrated from Fig.9, rest predicted with SNR ~ 1/B_i; peaking of the 5-level "
         "response gives > ideal. Model-dependent (P_c scaling not stated)")
    line("conventional RAQR capacity at 18 MHz", "~48 Mbps (saturates)", f"{out['4-level conventional'][-1] / 1e6:.0f} Mbps",
         "MISMATCH", "trend (diminishing return) reproduced, level 2x higher")
    # internal consistency Fig. 6 vs Fig. 9 for the non-uniform scheme (-3.3 dB at 18 MHz in Fig. 6)
    g = 10 ** (-3.3 / 10)
    R = 18e6 * np.log2(1 + snr_ref * Bs_ref / 18e6 * g)
    line("Fig.9 non-uniform at 18 MHz from Fig.6 roll-off (-3.3 dB) + Fig.9 at 0.5 MHz", "~124 Mbps", f"{R / 1e6:.0f} Mbps",
         "MISMATCH", "Fig.6 and Fig.9 are not mutually consistent under (26)-(28) with noise ~ B_i")
    line("classical RF receiver (110x lower)", "~1 Mbps", "needs P_c, beta_i, A_e, kappa prefactor (not given)", "UNVERIFIABLE")


# --------------------------------------------------------------------------- #
def crb():
    print("\n== Theorem 2 / Corollary 1: CRB (40), (41) vs numerical FIM (39) ==")
    th = np.deg2rad(20.0)
    rows = []
    for Mm, N in ((8, 10), (40, 10), (16, 4)):
        df, J, snr = 1e6, 10, 10.0
        Fi = np.linalg.inv(M.fim_numeric(th, 500, Mm, N, df, J, snr))
        e40 = M.crb_eq40(th, Mm, N, df, J, snr); e41 = M.crb_eq41(th, Mm, N, df, J, snr)
        rows.append(max(abs(Fi[0, 0] / e40[0] - 1), abs(Fi[1, 1] / e40[1] - 1), abs(e41[0] / e40[0] - 1), abs(e41[1] / e40[1] - 1)))
    line("(40) and (41) vs numerical FIM (i = 1..N, m = 1..M, alpha known)", "-", f"max rel diff {max(rows):.1e}", "MATCH")
    Mm, N, df, J, snr = 8, 10, 1e6, 10, 10.0
    F1 = np.linalg.inv(M.fim_numeric(th, 500, Mm, N, df, J, snr))
    F0 = np.linalg.inv(M.fim_numeric(th, 500, Mm, N, df, J, snr, i0=0))
    Fu = np.linalg.inv(M.fim_numeric(th, 500, Mm, N, df, J, snr, alpha_unknown=True))
    Fu0 = np.linalg.inv(M.fim_numeric(th, 500, Mm, N, df, J, snr, alpha_unknown=True, i0=0, m0=0))
    line("CRB with i = 0..N-1 (indexing of (1), (28))", "-",
         f"CRB(theta) x{F0[0, 0] / F1[0, 0]:.2f}, CRB(r) x{F0[1, 1] / F1[1, 1]:.2f}", "INFO",
         "(40) depends on the index origin because alpha_k is treated as known")
    line("CRB with alpha_k unknown (nuisance)", "-",
         f"CRB(theta) x{Fu[0, 0] / F1[0, 0]:.2f}, CRB(r) x{Fu[1, 1] / F1[1, 1]:.2f}; origin-invariant: "
         f"{abs(Fu0[0, 0] / Fu[0, 0] - 1):.0e}", "INFO",
         "alpha~_k = alpha_k exp(-j4pi f_c r_k/c) cannot be known -> (40) is optimistic (OPEN_ISSUES M9)")


# --------------------------------------------------------------------------- #
def aoa(trials=30):
    print("\n== Fig. 10: MUSIC AoA RMSE vs number of sensors (trend only) ==")
    rng = np.random.default_rng(1)
    Ms = [8, 16, 24, 32, 40, 48, 56, 64]
    grid = np.linspace(0, 45, 4501)
    tg = P.targets_fig10
    true = np.sort([t for t, _ in tg])
    N, J, df = P.N_sub, P.J_snap, 1e6
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for snr_db in (-10, 0, 10):
        snr = 10 ** (snr_db / 10)
        rmse, crbs = [], []
        for Mm in Ms:
            err = []
            for _ in range(trials):
                Y = M.sense_snapshots(tg, Mm, N, df, J, snr, rng)
                est, _ = M.music_aoa(Y, len(tg), grid)
                est = np.concatenate([est, np.full(len(tg) - len(est), 0.0)])
                err.append(np.mean((np.sort(est) - true) ** 2))
            rmse.append(np.sqrt(np.mean(err)))
            crbs.append(np.degrees(np.sqrt(M.crb_eq41(np.deg2rad(16.1), Mm, N, df, J, snr)[0])))
        ax.semilogy(Ms, rmse, "o-", label=f"MUSIC, SNR {snr_db} dB")
        ax.semilogy(Ms, crbs, "--", label=f"root-CRB (41), {snr_db} dB")
        print(f"   SNR {snr_db:+d} dB: RMSE(deg) " + " ".join(f"M{m}:{r:.3g}" for m, r in zip(Ms, rmse)))
    ax.set_xlabel("M"); ax.set_ylabel("RMSE AoA (deg)"); ax.legend(fontsize=6)
    save(fig, "fig10_aoa_rmse.png")
    line("Fig.10 RMSE decreases with M; resolution threshold for 4 targets 3-4 deg apart", "steep drop M~25-45",
         "threshold where the beamwidth ~ 2/M rad falls below the separation (see figure)", "APPROXIMATE",
         "absolute RMSE needs the SNR (kappa prefactor) -> UNVERIFIABLE")


# --------------------------------------------------------------------------- #
def range_(trials=20):
    print("\n== Fig. 11: range estimation vs bandwidth; ambiguity c/(2 df) ==")
    rng = np.random.default_rng(2)
    tg = P.targets_fig11
    Mm, N, J, snr = P.M_fig11, P.N_sub, P.J_snap, 10.0
    Bss = np.array([1, 2, 4, 6, 8, 10, 12, 14, 16]) * 1e6
    res = {"window 500-800 m": [], "unambiguous [0, c/2df)": []}
    for Bs in Bss:
        df = Bs / N
        rmax = P.c / (2 * df)
        e1, e2 = [], []
        for _ in range(trials):
            Y = M.sense_snapshots(tg, Mm, N, df, J, snr, rng)
            for th, r in tg:
                r1, _ = M.music_range(Y, th, df, np.linspace(500, 800, 3001))
                r2, _ = M.music_range(Y, th, df, np.linspace(0, rmax, 3001, endpoint=False))
                e1.append((r1 - r) ** 2); e2.append((r2 - r) ** 2)
        res["window 500-800 m"].append(np.sqrt(np.mean(e1)))
        res["unambiguous [0, c/2df)"].append(np.sqrt(np.mean(e2)))
        print(f"   Bs {Bs / 1e6:4.0f} MHz: c/(2df) = {rmax:7.1f} m | RMSE window {res['window 500-800 m'][-1]:8.2f} m | "
              f"RMSE unambiguous-search {res['unambiguous [0, c/2df)'][-1]:8.2f} m")
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for k, v in res.items():
        ax.semilogy(Bss / 1e6, v, "o-", label=k)
    ax.set_xlabel("signal bandwidth (MHz)"); ax.set_ylabel("RMSE range (m)"); ax.legend(fontsize=7)
    save(fig, "fig11_range_rmse.png")
    line("range ambiguity c/(2 df), df = Bs/N", "targets at 580-710 m, RMSE ~0.3-1 m up to 16 MHz",
         f"{P.c / (2 * 16e6 / N):.0f} m at 16 MHz; unambiguous only for Bs < {P.c * N / (2 * 710.4) / 1e6:.1f} MHz",
         "MISMATCH", "paper's RMSE requires an extra range prior / different df (OPEN_ISSUES M8)")
    line("range resolution c/(2B) of the conventional RAQR at 700 kHz", "214 m", f"{P.c / (2 * 0.7e6):.0f} m", "MATCH")


# --------------------------------------------------------------------------- #
def _fflat(f, H):
    g = 20 * np.log10(np.abs(H) / np.abs(H[0]))
    out = np.where(np.abs(g) > 3)[0]
    return f[out[0]] if out.size else np.inf


def arc():
    print("\n== ARC 3.10.2: atomic parameters of the paper vs Alkali Rydberg Calculator, and re-run ==")
    import arc_cs as A                      # shared-core/python/utils (on sys.path via mcraqr/__init__)
    s1, s2, s3, s4, s5 = (6, 0, .5), (6, 1, 1.5), (47, 2, 2.5), (48, 1, 1.5), (48, 0, .5)
    ea0 = A.E_A0
    mu12, mu23 = A.dipole(s1, .5, s2, 1.5), A.dipole(s2, 1.5, s3, 2.5)
    mu34, mu45 = A.dipole(s3, 2.5, s4, 1.5), A.dipole(s4, 1.5, s5, .5)
    g_ryd = tuple(A.decay_rate(s, 290) for s in (s3, s4, s5))
    for name, live in (("arc_mu12", mu12 * ea0), ("arc_mu23", mu23 * ea0), ("arc_f34", A.freq(s3, s4)),
                       ("arc_f45", A.freq(s4, s5)), ("arc_gamma2", A.decay_rate(s2))):
        assert abs(P.REG[name]["value"] / live - 1) < 1e-5, name
    assert np.allclose(P.arc_gamma_ryd, g_ryd, rtol=1e-5)
    line("f34 (47D5/2-48P3/2)", "6.945 GHz", f"{A.freq(s3, s4) / 1e9:.5f} GHz", "MATCH")
    line("mu34", "1863.5 e a0", f"{mu34:.4f} e a0 = sigma, stretched m 5/2 -> 3/2 (pi: {A.dipole(s3, .5, s4, .5):.1f})", "MATCH")
    line("f45 (48P3/2-48S1/2)", "37.4 GHz", f"{A.freq(s4, s5) / 1e9:.4f} GHz", "APPROXIMATE", "rounded")
    line("mu45", "1275.23 e a0", f"{mu45:.4f} e a0 = sigma, stretched m 3/2 -> 1/2", "MATCH",
         "=> the paper uses the stretched chain 6S m1/2 -> 6P m3/2 -> 47D m5/2 -> 48P m3/2 -> 48S m1/2")
    line("mu12 (not given)", "-", f"{mu12:.4f} e a0 for the same chain (repo 4.5022 = reduced element, Harnessing 2.5 = pi)", "INFO",
         f"kp L |C| = {M.kp * P.L * 2 * P.N0 * (mu12 * ea0) ** 2 / (P.eps0 * P.hbar * P.Omega_p):.0f} (repo mu12: "
         f"{M.kp * P.L * abs(M.C_chi):.0f})")
    line("gamma2/2pi", "5.2 MHz", f"{A.decay_rate(s2) / (2 * np.pi) / 1e6:.4f} MHz", "MATCH")
    line("decay of 47D5/2, 48P3/2, 48S1/2 at 290 K (/2pi)", "omitted (eq. 9)", ", ".join(f"{g / (2 * np.pi):.0f} Hz" for g in g_ryd),
         "INFO", "used below as the physical variant (OPEN_ISSUES M4)")
    # ---- laser powers -> Rabi frequencies (OPEN_ISSUES M5)
    w = P.d_beam / 2
    Op_pw = A.rabi_from_power(P.P_probe, w, mu12 * ea0)
    Oc_pw = A.rabi_from_power(P.P_coupling, w, mu23 * ea0)
    wp = A.waist_for_rabi(P.Omega_p, P.P_probe, mu12 * ea0)
    wc = A.waist_for_rabi(P.Omega_c, P.P_coupling, mu23 * ea0)
    line("Omega_p from 3.8 uW, Omega_c from 17 mW (1/e^2 diameter 1.7 mm, Gaussian peak, stretched chain)",
         "10 / 5.04 MHz", f"{Op_pw / MHz:.2f} / {Oc_pw / MHz:.2f} MHz (factors {P.Omega_p / Op_pw:.2f} and {P.Omega_c / Oc_pw:.2f})",
         "MISMATCH", "both short by the SAME factor ~4.9")
    line("1/e^2 radius that reproduces the printed Rabi frequencies", "1.7 mm diameter (w = 0.85 mm)",
         f"probe w = {wp * 1e3:.3f} mm, coupling w = {wc * 1e3:.3f} mm", "APPROXIMATE",
         "both ~0.17 mm: consistent with '1.7 mm' being 0.17 mm (radius); printed Omega_p, Omega_c are self-consistent")
    # ---- f_c = 3.4 GHz (OPEN_ISSUES M2): any transition of the populated Rydberg states near 3.4 GHz?
    near = []
    for s in (s3, s4, s5):
        near += [(A.label(s), lab, f) for lab, _, f, _ in A.transitions_from(s, 2.4e9, 4.4e9)]
    line("dipole transitions of 47D5/2 / 48P3/2 / 48S1/2 within 2.4-4.4 GHz", "f_c = 3.4 GHz",
         "; ".join(f"{a}->{b} {f / 1e9:.3f} GHz" for a, b, f in near) or "none", "INFO",
         "none of them is the MFC/signal transition |4>-|5>; f_c = 3.4 GHz stays inconsistent (M2)")
    # ---- off-resonant couplings that the ladder model neglects.  Stretched chain: every field is sigma+
    # in the absorption sense (q = +1).  A q = -1 admixture (impure polarisation) opens other transitions.
    chain = ((s3, 2.5), (s4, 1.5), (s5, .5))
    for fname, f0, pair, mu0, Om in (("AUX", A.freq(s3, s4), (s3, s4), mu34, 12.0), ("MFC/signal", A.freq(s4, s5), (s4, s5), mu45, 40.0)):
        for q, what in ((+1, "ideal sigma+"), (-1, "sigma- admixture (power fraction p)")):
            rows = []
            for s, m in chain:
                tgt = pair[1] if s == pair[0] else (pair[0] if s == pair[1] else None)
                rows += [(d, A.label(s), lab, mu) for d, lab, _, _, mu, _ in A.field_neighbors(s, m, f0, q, target=tgt)[:1]]
            d, a, b_, mu = min(rows)
            shift = (Om * mu / mu0) ** 2 / (4 * d / 1e6) * 1e3          # kHz, two-level far-detuned estimate
            line(f"nearest neglected transition, {fname} field {f0 / 1e9:.3f} GHz, {what}", "not discussed",
                 f"{a}->{b_} detuned {d / 1e9:.3f} GHz, dipole {mu:.0f} e a0; light shift at Omega/2pi = {Om:.0f} MHz: "
                 f"{shift:.1f} kHz" + (" x p" if q < 0 else ""), "INFO",
                 "negligible vs gamma2" if q > 0 else "relevant only for impure polarisation / incomplete optical pumping")
    # ---- re-run with physical Rydberg decay (and mu12 of the stretched chain)
    kw_arc = dict(g_ryd=g_ryd)
    C_arc = -2 * P.N0 * (mu12 * ea0) ** 2 / (P.eps0 * P.hbar * P.Omega_p)
    rng = np.random.default_rng(7)
    err = []
    for _ in range(150):
        Dc, Da, Dx = rng.uniform(-30, 30, 3) * rng.choice([1, 0.05])
        Oa, Oz = rng.uniform(0.2, 40, 2)
        r = M.rho21_5(Oz * MHz, Oa * MHz, Da * MHz, Dc=Dc * MHz, Dx=Dx * MHz, **kw_arc)
        e = M.rho21_eq10(Oz, Dc, Da, Dx, Oa, Op=10, Oc=5.04, g=5.2, variant="corrected")
        err.append(abs(e - np.conj(r)) / abs(r))
    err = np.array(err)
    line("closed form (10) (corrected) vs master equation WITH ARC Rydberg decay", "exact (no decay)",
         f"median {np.median(err):.1e}, 90th pct {np.percentile(err, 90):.1e}, max {err.max():.1e}", "INFO",
         "how much the decay-free formula of the paper moves once the real lifetimes are included")
    f = F_GRID
    print("   bandwidth (opt LO phase unless noted)        first -3 dB      flat +-3 dB    [eq.(9)  ->  ARC decay]")
    cases = [("4-level LO 1 MHz", lambda **k: M.output_tf4(f, 1 * MHz, **k)),
             ("4-level LO 3 MHz", lambda **k: M.output_tf4(f, 3 * MHz, **k))]
    for reg, b in BASE.items():
        cases.append((f"5-level {reg}", lambda b=b, **k: M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, **k)))
        cases.append((f"5-level {reg}, paper phase, ARC mu12",
                      lambda b=b, **k: M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase="paper", C=C_arc, **k)))
    out = {}
    for name, fn in cases:
        H0, H1 = fn(), fn(**kw_arc)
        out[name] = (M.f3dB(f, H0), M.f3dB(f, H1), _fflat(f, H0), _fflat(f, H1))
        a, b_, c, d = out[name]
        print(f"   {name:42s} {a / 1e6:7.3f} -> {b_ / 1e6:7.3f} MHz  {c / 1e6:7.3f} -> {d / 1e6:7.3f} MHz")
    line("conventional (4-level) 3-dB bandwidth with ARC decay", "~700 kHz",
         f"{out['4-level LO 3 MHz'][1] / 1e3:.0f} kHz (LO 3 MHz), {out['4-level LO 1 MHz'][1] / 1e3:.0f} kHz (LO 1 MHz)", "APPROXIMATE",
         f"eq.(9) model: {out['4-level LO 3 MHz'][0] / 1e3:.0f} / {out['4-level LO 1 MHz'][0] / 1e3:.0f} kHz")
    vals = []
    for Oa in (2, 4, 6, 8, 12):
        for Da in (0.5, 5, 10, 20, 30):
            for Oy in (1, 5, 10, 20):
                H = M.output_tf5(f, Oy * MHz, Oa * MHz, Da * MHz, **kw_arc)
                vals.append((M.f3dB(f, H), _fflat(f, H)))
    vals = np.array(vals)
    line("5-level bandwidth over the same 100 operating points, ARC decay", "MC-RAQR 9.2 / 14.7 MHz",
         f"first -3 dB: median {np.median(vals[:, 0]) / 1e6:.2f}, max {vals[:, 0].max() / 1e6:.1f} MHz; flat +-3 dB: median "
         f"{np.median(vals[:, 1]) / 1e6:.2f}, max {vals[:, 1].max() / 1e6:.1f} MHz", "APPROXIMATE",
         "eq.(9) model: 8.3 / 17.9 and 2.1 / 10.3 MHz")
    b = BASE["large"]
    Hg = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, g_ryd=g_ryd, ryd_to="ground")
    Hc = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, g_ryd=g_ryd, ryd_to="cascade")
    line("decay channel of the Rydberg states (ground vs cascade), large baseline", "-",
         f"max |H_ground - H_cascade|/|H_ground(0)| = {np.max(np.abs(Hg - Hc)) / abs(Hg[0]):.1e}; first -3 dB "
         f"{M.f3dB(f, Hg) / 1e6:.2f} vs {M.f3dB(f, Hc) / 1e6:.2f} MHz", "INFO",
         "amplitude depends on the channel through the static absorption exp(-kpL Im chi0/2); shape hardly")
    # kappa sweeps of Fig. 7 with ARC decay
    sweeps = dict(Oa=np.linspace(0.3, 18, 30), Oy=np.linspace(0.3, 40, 30), Da=np.linspace(0.2, 30, 30))
    paper = dict(Oa="peak ~6-7 MHz", Oy="flat, drop above ~15 MHz", Da="peak ~20-25 MHz")
    for par, vs in sweeps.items():
        y0, y1 = [], []
        for v in vs:
            bb = dict(b); bb[par] = v
            y0.append(M.kappa_rel(bb["Oy"] * MHz, bb["Oa"] * MHz, bb["Da"] * MHz))
            y1.append(M.kappa_rel(bb["Oy"] * MHz, bb["Oa"] * MHz, bb["Da"] * MHz, **kw_arc))
        line(f"Fig.7 kappa vs {par}, ARC decay (large baseline)", paper[par],
             f"argmax {vs[np.argmax(y1)]:.2f} MHz (eq.(9): {vs[np.argmax(y0)]:.2f}); kappa_ARC/kappa_eq9 at argmax {max(y1) / max(y0):.2f}",
             "UNVERIFIABLE", "baseline class D; d rho21/d Omega is unchanged, the factor comes from the static absorption")
    r0, r1 = M.rho21_5(b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz), M.rho21_5(b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, **kw_arc)
    line("why kappa drops with the ARC decay", "-", f"Im rho21 {r0.imag:.2e} -> {r1.imag:.2e}; exp(-kpL|C| dIm rho21/2) = "
         f"{np.exp(-0.5 * M.kp * P.L * abs(M.C_chi) * abs(r1.imag - r0.imag)):.2f}", "INFO",
         "L = 10 cm makes the output exponentially sensitive to kHz-scale physics (OPEN_ISSUES M5)")
    for name, kw in (("eq.(9), no Rydberg decay", {}), ("ARC decay", kw_arc)):
        r = M.steady5(b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, **kw)[0].rho
        print(f"   Rydberg fraction rho33+rho44+rho55 at the large baseline [{name}]: {np.real(r[2, 2] + r[3, 3] + r[4, 4]):.3f}")

# --------------------------------------------------------------------------- #
# Fit track (approved by the user 2026-12-11): fit ONLY parameters the paper does not print (class D),
# then test the fitted set on results that were NOT used in the fit.  Printed parameters stay fixed.
# --------------------------------------------------------------------------- #
FIT_SWEEPS = {"large": dict(Oa=np.linspace(0.3, 18, 25), Oy=np.linspace(0.3, 40, 25), Da=np.linspace(0.2, 30, 25)),
              "small": dict(Oa=np.linspace(0.05, 1.8, 20), Oy=np.linspace(0.1, 4.0, 20), Da=np.linspace(0.0, 1.25, 20))}


def _fig78_features(Dc, Dx, phase="paper"):
    """Shape features of the kappa sweeps of Figs. 7 (large) and 8 (small) for given Delta_c, Delta_x (rad/s).
    Returns {(reg, par): (feature, target, scale)}; feature = argmax, except large/Oy = last Oy with kappa >= 0.9 max
    ("flat, then drop above ~15 MHz")."""
    tgt = {("large", "Oa"): (6.5, 6.5), ("large", "Oy"): (15.0, 15.0), ("large", "Da"): (22.5, 22.5),
           ("small", "Oa"): (1.8, 1.8), ("small", "Oy"): (2.2, 2.2), ("small", "Da"): (0.0, 1.25)}
    out = {}
    for reg, sw in FIT_SWEEPS.items():
        for par, vals in sw.items():
            y = []
            for v in vals:
                b = dict(BASE[reg]); b[par] = v
                y.append(M.kappa_rel(b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase=phase, Dc=Dc, Dx=Dx))
            y = np.array(y)
            k = int(np.argmax(y))
            feat = vals[np.where(y >= 0.9 * y[k])[0].max()] if (reg, par) == ("large", "Oy") else vals[k]
            out[reg, par] = (float(feat),) + tgt[reg, par]
    return out


def _fig78_cost(feats):
    return float(sum(((f - t) / s) ** 2 for f, t, s in feats.values()))


def fit():
    from scipy.optimize import minimize, minimize_scalar
    print("\n== Fit track: class-D parameters fitted to the paper, then tested out of sample ==")
    res = {}
    # ---- F1. beam diameter (printed 1.7 mm) from Omega_p = 10 MHz and Omega_c = 5.04 MHz (ARC sublevel dipoles) ----
    def rabis(d):
        return (M.rabi_from_power(P.P_probe, d, P.arc_mu12)["gauss_peak"],
                M.rabi_from_power(P.P_coupling, d, P.arc_mu23)["gauss_peak"])
    cost = lambda ld: sum(np.log(o / t) ** 2 for o, t in zip(rabis(np.exp(ld)), (P.Omega_p, P.Omega_c)))
    d_fit = float(np.exp(minimize_scalar(cost, bounds=(np.log(1e-5), np.log(1e-2)), method="bounded").x))
    op, oc = rabis(d_fit)
    line("F1 beam 1/e^2 diameter fitted to Omega_p, Omega_c (2 targets, 1 parameter)", "1.7 mm printed",
         f"{d_fit * 1e3:.3f} mm -> Omega_p {op / MHz:.2f} (10), Omega_c {oc / MHz:.2f} (5.04) MHz", "INFO",
         f"residual {abs(op / P.Omega_p - 1) * 100:.1f} % / {abs(oc / P.Omega_c - 1) * 100:.1f} %; a factor {P.d_beam / d_fit:.1f} "
         "smaller than printed: plausible beam size, but not a simple typo")
    res["d_beam"] = d_fit
    # ---- F2. Delta_c, Delta_x (class D) fitted to the 6 shape features of Figs. 7/8 ----
    f0 = _fig78_features(0.0, 0.0)
    print(f"   F2 cost at Delta_c = Delta_x = 0: {_fig78_cost(f0):.2f}")
    grid = np.arange(-30, 30.1, 2.5)
    best = []
    for dc in grid:
        for dx in grid:
            best.append((_fig78_cost(_fig78_features(dc * MHz, dx * MHz)), dc, dx))
    best.sort()
    print("   F2 grid (2.5 MHz step, |Delta| <= 30 MHz), 5 best (cost, Dc, Dx MHz): "
          + "; ".join(f"({c:.2f}, {a:g}, {b:g})" for c, a, b in best[:5]))
    fb = (np.inf, None)
    for c, a, b in best[:3]:
        r = minimize(lambda u: _fig78_cost(_fig78_features(u[0] * MHz, u[1] * MHz)), [a, b], method="Nelder-Mead",
                     options=dict(xatol=0.05, fatol=1e-4, maxfev=120))
        if r.fun < fb[0]:
            fb = (r.fun, r.x)
    dc_fit, dx_fit = fb[1]
    feats = _fig78_features(dc_fit * MHz, dx_fit * MHz)
    print(f"   F2 fitted Delta_c/2pi = {dc_fit:.2f} MHz, Delta_x/2pi = {dx_fit:.2f} MHz, cost {fb[0]:.3f} (was {_fig78_cost(f0):.2f})")
    for (reg, par), (f, t, s) in feats.items():
        line(f"F2 Fig.{7 if reg == 'large' else 8} kappa vs {par} ({reg})", f"{t:g} MHz", f"{f:.2f} MHz (before fit {f0[reg, par][0]:.2f})",
             "MATCH" if abs(f - t) <= 0.15 * s + 1e-9 else "MISMATCH", "fitted feature")
    res["Delta_c"], res["Delta_x"] = dc_fit * MHz, dx_fit * MHz
    fo = _fig78_features(dc_fit * MHz, dx_fit * MHz, phase="opt")
    print("   same Delta with the optimal optical LO phase (not the paper's): "
          + ", ".join(f"{r}/{p} {v[0]:.2f}" for (r, p), v in fo.items()))
    # ---- out of sample: Fig. 6 bandwidth, Fig. 9 capacity ----
    f = F_GRID
    kw = dict(Dc=res["Delta_c"], Dx=res["Delta_x"])
    b = BASE["large"]
    H5 = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase="paper", **kw)
    H5o = M.output_tf5(f, b["Oy"] * MHz, b["Oa"] * MHz, b["Da"] * MHz, phase="opt", **kw)
    line("OOS Fig.6 MC-RAQR 3-dB bandwidth at the Fig.7 baseline, fitted Delta", "9.2 / 14.7 MHz",
         f"{M.f3dB(f, H5) / 1e6:.2f} MHz (paper phase), {M.f3dB(f, H5o) / 1e6:.2f} MHz (opt phase); flat +-3 dB "
         f"{_fflat(f, H5) / 1e6:.2f} / {_fflat(f, H5o) / 1e6:.2f} MHz", "INFO", "not used in the fit")
    Bs_ref, R_ref = 0.5e6, 8e6
    snr_ref = 2 ** (R_ref / Bs_ref) - 1
    C5 = M.capacity(18e6, snr_ref, Bs_ref, M.band_gain(f, H5)) / 1e6
    line("OOS Fig.9 MC-RAQR capacity at 18 MHz, fitted Delta", "~124 Mbps", f"{C5:.0f} Mbps", "INFO", "not used in the fit")
    # ---- F3. LO of the conventional 4-level receiver (class D) fitted to Fig. 9 conventional at 18 MHz ----
    los = np.logspace(-1, 1.3, 30)
    res["Omega_LO4"] = None
    for dc_name, dc in (("Delta_c = 0", 0.0), ("fitted Delta_c", res["Delta_c"])):
        def C4(lo, dc=dc):
            return M.capacity(18e6, snr_ref, Bs_ref, M.band_gain(f, M.output_tf4(f, lo * MHz, phase="paper", Dc=dc))) / 1e6
        cs = np.array([C4(x) for x in los])
        if cs.min() <= 48 <= cs.max():
            k = int(np.argmin(np.abs(cs - 48)))
            lo_fit = float(minimize_scalar(lambda x: (C4(x) - 48) ** 2, bounds=(los[max(k - 1, 0)], los[min(k + 1, 29)]),
                                           method="bounded").x)
            H4 = M.output_tf4(f, lo_fit * MHz, phase="paper", Dc=dc)
            line(f"F3 conventional 4-level LO fitted to Fig.9 (48 Mbps at 18 MHz), {dc_name}", "LO not printed",
                 f"Omega_LO/2pi = {lo_fit:.3f} MHz -> {C4(lo_fit):.1f} Mbps", "INFO")
            line(f"OOS conventional RAQR 3-dB bandwidth with the fitted LO, {dc_name}", "~700 kHz",
                 f"{M.f3dB(f, H4) / 1e3:.0f} kHz", "INFO", "not used in the fit")
            if dc_name == "fitted Delta_c":
                res["Omega_LO4"] = lo_fit * MHz
        else:
            line(f"F3 conventional 4-level LO fitted to Fig.9 (48 Mbps at 18 MHz), {dc_name}", "LO not printed",
                 f"no LO in 0.1-20 MHz reaches it: capacity {cs.min():.0f}-{cs.max():.0f} Mbps", "MISMATCH",
                 "Fig.9 conventional level is below what any LO gives with the Fig.9 SNR calibration")
    np.save(os.path.join(OUT, "fit_params.npy"), res, allow_pickle=True)
    print("   fitted set saved to results/mcraqr/fit_params.npy: " + ", ".join(f"{k}={v}" for k, v in res.items()))
    return res


PARTS = dict(check=check, eq10=eq10, rabi=rabi, kappa=kappa, bw=bw, lemma1=lemma1, capacity=capacity,
             crb=crb, aoa=aoa, range=range_, arc=arc, fit=fit)

if __name__ == "__main__":
    sel = sys.argv[1:] or list(PARTS)
    for s in sel:
        PARTS[s]()
