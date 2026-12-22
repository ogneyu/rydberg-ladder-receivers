"""Reproduce the figures / numbers of the Harnessing paper and print paper-vs-simulation.

Run from <worktree>/python:   python -m harnessing.run_figs [fig ...]
figs: core fig3 fig4 fig6 fig7 snr mi ser arc fit    (default: all; fit = fit track, class-D/optical-depth fit + out-of-sample tests)
Output PNGs -> <worktree>/results/harnessing/ ; numbers -> stdout (copied into research/VALIDATION.md)
"""
from __future__ import annotations

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar

from . import model as M
from . import params as P

TWO_PI = 2 * np.pi
MHz = TWO_PI * 1e6
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "harnessing")
os.makedirs(OUT, exist_ok=True)
DIST = np.logspace(0, 5, 41)


def db(x):
    return 10 * np.log10(x)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=130)
    plt.close(fig)
    print(f"   -> {name}")


def line(tag, paper, sim, status, note=""):
    print(f"  [{status}] {tag}: paper = {paper} | sim = {sim}" + (f" | {note}" if note else ""))


# --------------------------------------------------------------------------- #
GAMMA_FWHM = None


def gamma_fwhm():
    global GAMMA_FWHM
    if GAMMA_FWHM is None:
        GAMMA_FWHM = M.eit_fwhm()[0]
    return GAMMA_FWHM


def core():
    print("\n== Core analytic quantities (eq. 27, 28, 77-79, 83) ==")
    line("Gamma (4-level HWHM)/2pi", "-", f"{M.Gamma4 / MHz:.3f} MHz", "B")
    line("Omega_LO,opt = Gamma/sqrt3 (eq.79)", "4.23 MHz", f"{M.Omega_LO_opt / MHz:.3f} MHz", "MATCH")
    line("Omega_LO eq.(83)", "-", f"{M.Omega_LO_opt_eq83 / MHz:.3f} MHz", "B")
    line("Abar, alpha = kp L C0 Abar", "-", f"Abar={M.Abar:.4f}, alpha={M.alpha:.2f}", "B")
    worst = max(abs(abs(M.rho21(o * MHz, g3=0, g4=0).imag) - M.rho21_eq27(o * MHz)) / M.rho21_eq27(o * MHz)
                for o in [0.3, 1, 4.23, 8, 15])
    line("eq.(27) vs master equation (gamma3=gamma4=0, resonant)", "exact", f"max rel err {worst:.1e}", "MATCH",
         "magnitude; paper's sign convention gives +j (absorption <-> Im rho21<0 in the repo convention)")
    fw = gamma_fwhm()
    line("EIT FWHM (Delta_c) at Omega_RF=0", f"2*Gamma3_HWHM (eq.77) = {2 * M.Gamma3_hwhm / MHz:.2f} MHz",
         f"{fw / MHz:.2f} MHz (numeric, gamma3,gamma4 incl.)", "APPROXIMATE")
    # optimum LO numerically
    opt_full = minimize_scalar(lambda x: -M.kappa_numeric(x * MHz), bounds=(0.2, 15), method="bounded").x
    opt_0 = minimize_scalar(lambda x: -M.kappa_numeric(x * MHz, g3=0, g4=0), bounds=(0.2, 15), method="bounded").x
    line("numeric argmax |dP_out/dOmega| (full 4-level)", "4.67 MHz (QuTiP, Fig.6a)", f"{opt_full:.2f} MHz", "MISMATCH",
         "alpha=17.8 makes P0bar(Omega) dominate; see OPEN_ISSUES H3")
    line("same with gamma3=gamma4=0", "-", f"{opt_0:.2f} MHz", "B")
    # optimum vs alpha (analytic kappa with exponential)
    alphas = np.logspace(-1, 1.5, 40)
    opts = []
    for a in alphas:
        f = lambda x: -(np.exp(a * M.Lam(x * MHz)) * abs(M.dLam(x * MHz)))
        opts.append(minimize_scalar(f, bounds=(0.05, 15), method="bounded").x)
    opts = np.array(opts)
    if opts.max() < 4.67:
        line("can any alpha put the optimum at 4.67 MHz?", "4.67 MHz", f"no: optimum <= {opts.max():.2f} MHz (alpha->0 limit Gamma/sqrt3)", "MISMATCH",
             "4.67 > Gamma/sqrt3 requires a different Gamma (different Omega_p/Omega_c/gamma2 or Doppler)")
    else:
        line("alpha that puts the optimum at 4.67 MHz", "-", f"alpha = {np.interp(-4.67, -opts, alphas):.2f}", "B")
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.semilogx(alphas, opts, label="argmax e^{alpha Lambda}|Lambda'|")
    ax.axhline(M.Omega_LO_opt / MHz, ls="--", c="k", label="Gamma/sqrt(3) (eq.79)")
    ax.axhline(4.67, ls=":", c="r", label="paper QuTiP 4.67 MHz")
    ax.axvline(M.alpha, c="g", ls="-.", label=f"alpha from paper params = {M.alpha:.1f}")
    ax.set_xlabel("alpha = kp L C0 Abar"); ax.set_ylabel("optimal Omega_LO/2pi (MHz)"); ax.legend(fontsize=7)
    save(fig, "core_optimal_LO_vs_alpha.png")
    # alpha implied by Fig. 6(a): P_out(0.2 MHz)/P_out(8 MHz) ~ 8.8e-6/3.5e-6
    ratio = 8.8e-6 / 3.5e-6
    a_fig = np.log(ratio) / (M.Lam(0.2 * MHz) - M.Lam(8 * MHz))
    line("alpha implied by Fig.6(a) P_out(0.2MHz)/P_out(8MHz)~2.5", f"~{a_fig:.2f}", f"{M.alpha:.2f}", "MISMATCH",
         "factor ~10: consistent with L=1 mm instead of 1 cm, or N0 10x smaller (hypothesis)")
    # blockade check (Sec. IV-B)
    eta_R, rb = 3e-4, 13e-6
    V_true = 4 * np.pi * rb ** 3 / 3
    line("blockade volume 4pi rb^3/3 (rb=13um)", "1.2e-13 m^3", f"{V_true:.2e} m^3", "MISMATCH")
    line("N_b = eta_R N0 V_b", "0.02", f"{eta_R * P.N0 * 1.2e-13:.2f} (paper V) / {eta_R * P.N0 * V_true:.3f} (true V)",
         "MISMATCH", "both > paper value; conclusion Nb<<1 holds only with true V (0.13)")
    line("eta_R <~ (Omega_p/Omega_c)^2", "3e-4", f"{(P.Omega_p / P.Omega_c) ** 2:.0f}", "MISMATCH",
         "printed bound is >1; probably (Omega_c/Omega_p)^2-type estimate intended")
    # LDR
    b = M.ldr_bounds(M.Omega_LO_opt)
    line("LDR upper bound at Omega_LO,opt, eps=1%", "Omega'''=sqrt(6 eps|L'|/|L'''|) (eq.58)",
         f"eq58 {b['third_eq58'] / MHz:.3f} MHz, corrected (cos^3=(3cos+cos3)/4) {b['third_corrected'] / MHz:.3f} MHz", "B",
         "eq.(58) differs by factor 2 from the harmonic definition; see OPEN_ISSUES")


def fig3():
    print("\n== Fig. 3: P_out vs Delta_c and Omega_RF (LO-free) ==")
    Dc = np.linspace(-20, 20, 801) * MHz
    Oms = np.array([0, 1, 4, 8, 12]) * MHz
    Pm = M.pout_vs(Oms, Dc)
    fig, ax = plt.subplots(figsize=(6, 4))
    for Om, p in zip(Oms, Pm):
        ax.plot(Dc / MHz, p * 1e6, label=f"Omega_RF/2pi={Om / MHz:.0f} MHz")
        if Om > 0:
            pk = [Dc[i] for i in range(1, len(Dc) - 1) if p[i] > p[i - 1] and p[i] > p[i + 1]]
            pk = np.array(pk) / MHz
            line(f"AT peaks, Omega_RF/2pi={Om / MHz:.0f} MHz", f"+-{Om / MHz / 2:.1f} MHz",
                 f"{np.round(pk, 2)} MHz", "MATCH" if len(pk) == 2 and abs(abs(pk).mean() - Om / MHz / 2) < 0.25 * Om / MHz / 2 + 0.1 else "APPROXIMATE",
                 f"peak P_out = {p.max() * 1e6:.2f} uW")
    line("P_out scale", "~1e-5 (Fig.3 z axis 0..1e-5)", f"max {Pm.max():.2e} W", "APPROXIMATE", "P_in = 20.7 uW")
    ax.set_xlabel("Delta_c/2pi (MHz)"); ax.set_ylabel("P_out (uW)"); ax.legend(fontsize=7)
    save(fig, "fig3_pout_vs_detuning.png")


def fig4():
    print("\n== Fig. 4: heat map vs R = Omega_RF/Gamma_FWHM ==")
    fw = gamma_fwhm()
    R = np.linspace(0.05, 10, 120)
    Dc = np.linspace(-10, 10, 401) * MHz
    Pm = M.pout_vs(R * fw, Dc)
    npk, sep = [], []
    for p in Pm:
        idx = [i for i in range(1, len(Dc) - 1) if p[i] > p[i - 1] and p[i] > p[i + 1]]
        npk.append(len(idx))
        sep.append((Dc[idx[-1]] - Dc[idx[0]]) if len(idx) >= 2 else 0.0)
    npk = np.array(npk)
    R_split = R[np.argmax(npk >= 2)]
    line("threshold R where two AT peaks appear", "R = 1", f"R = {R_split:.2f} (Gamma_FWHM/2pi = {fw / MHz:.2f} MHz)",
         "APPROXIMATE" if 0.5 < R_split < 2 else "MISMATCH")
    sep = np.array(sep)
    ok = sep > 0
    slope = np.polyfit(R[ok][R[ok] > 3], sep[ok][R[ok] > 3] / fw, 1)[0]
    line("peak separation / Gamma_FWHM for R>3", "= R (peaks at +-Omega_RF/2)", f"slope {slope:.3f}", "MATCH" if abs(slope - 1) < 0.05 else "APPROXIMATE")
    line("dashed loci Delta_c/2pi = +-R (Fig.4)", "peaks at +-R MHz", f"peaks at +-R*Gamma_FWHM/(2*2pi) = +-{fw / MHz / 2:.2f} R MHz",
         "MISMATCH" if abs(fw / MHz / 2 - 1) > 0.2 else "MATCH", "paper loci imply Gamma_FWHM/2pi = 2 MHz")
    fig, ax = plt.subplots(figsize=(6, 4))
    im = ax.pcolormesh(Dc / MHz, R, Pm * 1e6, shading="auto")
    ax.plot(R * fw / 2 / MHz, R, "w--", lw=0.8); ax.plot(-R * fw / 2 / MHz, R, "w--", lw=0.8)
    ax.axhline(1, c="y", ls=":")
    ax.set_xlabel("Delta_c/2pi (MHz)"); ax.set_ylabel("R = Omega_RF/Gamma_FWHM")
    fig.colorbar(im, label="P_out (uW)")
    save(fig, "fig4_heatmap_R.png")


def fig6():
    print("\n== Fig. 6: LO-dressed P_out vs Omega_total, harmonics ==")
    Om = np.linspace(0.05, 10, 200) * MHz
    p_num = np.array([M.pout(M.rho21(o)) for o in Om])
    p_ana = M.P0bar(Om)  # P_in e^{-alpha(1-Lambda)}
    line("P_out(Omega_total -> 0.2 MHz) / P_out(8 MHz)", "8.8e-6 / 3.5e-6 W (read from Fig.6a)",
         f"{M.pout(M.rho21(0.2 * MHz)):.2e} / {M.pout(M.rho21(8 * MHz)):.2e} W", "MISMATCH", "alpha=17.8, see core()")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].semilogy(Om / MHz, p_num, label="master eq. (gamma3,4 incl.)")
    ax[0].semilogy(Om / MHz, p_ana, "--", label="analytic P_in e^{-a(1-Lambda)}")
    ax[0].axvline(M.Omega_LO_opt / MHz, c="k", ls=":", label="Gamma/sqrt3")
    ax[0].set_xlabel("Omega_total/2pi (MHz)"); ax[0].set_ylabel("P_out (W)"); ax[0].legend(fontsize=7)
    # harmonics at Omega_LO,opt for growing Omega_RF
    Orf = np.array([0.02, 0.1, 0.5, 1.5, 3.0]) * MHz
    h2, h3 = [], []
    for o in Orf:
        _, Pk, p, th = M.harmonics(M.Omega_LO_opt, o, n_t=128)
        h2.append(abs(Pk[1]) / abs(Pk[0])); h3.append(abs(Pk[2]) / abs(Pk[0]))
        if o in (0.5 * MHz, 1.5 * MHz, 3.0 * MHz):
            ax[1].plot(th, p, label=f"Omega_RF/2pi={o / MHz} MHz")
    ax[1].set_xlabel("theta = 2pi Delta_f t"); ax[1].set_ylabel("P_out (W)"); ax[1].legend(fontsize=7)
    save(fig, "fig6_pout_vs_omega_total.png")
    for o, a2, a3 in zip(Orf / MHz, h2, h3):
        print(f"     Omega_RF/2pi={o:5.2f} MHz: |P(2df)|/|P(df)| = {a2:.3e}, |P(3df)|/|P(df)| = {a3:.3e}")
    line("2nd harmonic at Omega_LO,opt", "vanishes (Sec. IV-B)", f"{h2[2]:.2e} of fundamental at 0.5 MHz", "MISMATCH",
         "Lambda''=0 cancels the Lorentzian term but exp(alpha*dLambda) adds (alpha kappa_rho Omega_RF)^2/4")
    kap_num = M.kappa_numeric(M.Omega_LO_opt)
    kap_ana = M.kappa_analytic(M.Omega_LO_opt)
    line("kappa at Omega_LO,opt", "eq.(28) analytic", f"numeric {kap_num:.3e} vs analytic {kap_ana:.3e} W/(rad/s)", "APPROXIMATE",
         "difference from gamma3,gamma4 (eq.27 sets them to 0)")
    line("small-signal validity alpha*kappa_rho*Omega_RF << 1", "assumed (eq.81)",
         f"=1 at Omega_RF/2pi = {1 / (M.alpha * abs(M.dLam(M.Omega_LO_opt))) / MHz:.2f} MHz; Fig.6c uses up to 3 MHz", "B")


def fig7():
    print("\n== Fig. 7: received-power map of the LO-dressed receiver (linear dynamic range) ==")
    fw = gamma_fwhm()
    Aeff = M.A_eff_rydberg(fw)
    OLO = np.logspace(-1, np.log10(30), 60) * MHz
    up, lo = [], []
    for o in OLO:
        b = M.ldr_bounds(o)
        om_max = b["third_corrected"] if abs(o - M.Omega_LO_opt) / M.Omega_LO_opt < 0.02 else b["second_eq57"]
        E = om_max * P.hbar / P.mu_RF
        up.append(E ** 2 / (2 * P.Z0) * Aeff)
        kap = M.kappa_analytic(o)
        # minimum detectable: SNR(52) = 1  -> P_Rx,min = noise / (G R_L D^2 kappa^2 (mu/hbar)^2)
        snr1 = M.snr_lodressed(1.0, fw, kap, M.P0bar(o))
        lo.append(1.0 / snr1)
    up, lo = np.array(up), np.array(lo)
    width = 10 * np.log10(up / lo)
    k = np.argmax(width)
    line("Omega_LO maximising the dynamic range", "Omega_LO,opt (Fig.7)", f"{OLO[k] / MHz:.2f} MHz", "APPROXIMATE",
         "depends on eps (D) and on the noise model units")
    line("P_Rx,max at Omega_LO,opt", "~ -90 dBm (read Fig.7)", f"{10 * np.log10(np.interp(M.Omega_LO_opt, OLO, up) * 1e3):.1f} dBm", "UNVERIFIABLE",
         f"eps = {P.eps_THD} assumed")
    line("P_Rx,min at Omega_LO,opt", "~ -165 dBm (read Fig.7)", f"{10 * np.log10(np.interp(M.Omega_LO_opt, OLO, lo) * 1e3):.1f} dBm", "UNVERIFIABLE")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.semilogx(OLO / MHz, 10 * np.log10(up * 1e3), label="P_Rx,max (THD = eps)")
    ax.semilogx(OLO / MHz, 10 * np.log10(lo * 1e3), "--", label="P_Rx,min (SNR = 1)")
    ax.axvline(M.Omega_LO_opt / MHz, c="k", ls=":")
    ax.set_xlabel("Omega_LO/2pi (MHz)"); ax.set_ylabel("P_Rx (dBm)"); ax.legend(fontsize=7)
    save(fig, "fig7_power_map.png")


def _G_Ry(d, fw):
    """eq. (45) dP_out/dE_RF at Delta_c = 0 and the received field (LO-free operating point)."""
    E = M.E_field(d)
    hE = 1e-4 * E
    Om = lambda e: P.mu_RF * e / P.hbar
    return abs(M.pout(M.rho21(Om(E + hE))) - M.pout(M.rho21(Om(E - hE)))) / (2 * hE)


def snr_curves(dist=DIST):
    fw = gamma_fwhm()
    Aeff = M.A_eff_rydberg(fw)
    kap_fix = M.kappa_analytic(M.Omega_LO_opt)
    P_dc = M.P0bar(M.Omega_LO_opt)
    res = dict(d=dist)
    res["conv"] = M.snr_conv(M.P_rx_conv(dist))
    GRy = np.array([_G_Ry(d, fw) for d in dist])
    res["lofree"], R = M.snr_lofree(dist, fw, GRy)
    res["lofree_pen"], _ = M.snr_lofree(dist, fw, GRy, G_variant="penalty")
    res["lofree_sql"], _ = M.snr_lofree(dist, fw, GRy, sql=True)
    res["R"] = R
    PRx = M.flux(dist) * Aeff
    res["lod_fixed"] = M.snr_lodressed(PRx, fw, kap_fix, P_dc)
    res["lod_sql"] = M.snr_lodressed(PRx, fw, kap_fix, P_dc, sql=True)
    ad = []
    for d, prx in zip(dist, PRx):
        Om = M.Omega_RF_of_d(d)
        _, Pk, _, _ = M.harmonics(M.Omega_LO_opt, Om, n_t=128, n_harm=6)
        kap = abs(Pk[0]) / Om
        thd2 = np.sum(np.abs(Pk[1:]) ** 2) / abs(Pk[0]) ** 2
        ad.append(M.snr_lodressed(prx, fw, kap, P_dc, thd2=thd2))
    res["lod_adapt"] = np.array(ad)
    res["Aeff"] = Aeff
    return res


def snr():
    print("\n== Fig. 5 / Fig. 8: SNR vs distance ==")
    fw = gamma_fwhm()
    r = snr_curves()
    print(f"   Gamma_FWHM/2pi = {fw / MHz:.2f} MHz, A_eff(17) = {r['Aeff']:.3e} m^2, N_atoms = {P.N_atoms:.3e}")
    pick = [1, 10, 100, 1000, 10000, 100000]
    print("   d[m]   conv   LO-free(eq50) LO-free(pen) LO-free SQL  LOd fixed  LOd adapt  LOd SQL    R")
    for d in pick:
        i = np.argmin(abs(r["d"] - d))
        print(f"   {d:>6}  " + "  ".join(f"{db(r[k][i]):9.1f}" for k in
              ["conv", "lofree", "lofree_pen", "lofree_sql", "lod_fixed", "lod_adapt", "lod_sql"]) + f"  {r['R'][i]:8.3f}")
    def slope(key, lo, hi):
        i, j = np.argmin(abs(r["d"] - lo)), np.argmin(abs(r["d"] - hi))
        return (db(r[key][j]) - db(r[key][i])) / np.log10(r["d"][j] / r["d"][i])
    line("conventional slope", "-20 dB/dec (Fig.8)", f"{slope('conv', 1, 1e5):.1f} dB/dec", "MATCH")
    line("conventional SNR at 1 m", "~90 dB (read Fig.8)", f"{db(r['conv'][0]):.1f} dB", "APPROXIMATE",
         "literal SNR_conv = G P/(G^2 s_ex^2+s_TN^2) (G_LNA not cancelled)")
    line("LO-free slope for R>>1 (d=1..10 m)", "-20 dB/dec in Fig.8 (tracks conventional); text: 'Friis SNR x constant gain'",
         f"eq.(50) literal {slope('lofree', 1, 10):.1f} dB/dec; G->penalty-only {slope('lofree_pen', 1, 10):.1f} dB/dec", "MISMATCH",
         "eq.(49) G(R)=R^2/(1+1/2R^2) grows as R^2 -> -40 dB/dec; see OPEN_ISSUES H5")
    line("LO-free slope for R<<1 (d=1e3..1e4 m)", "~-60 dB/dec (Fig.8 green), Fig.5 annotations 24.17 -> -33.82 dB",
         f"{slope('lofree', 1e3, 1e4):.1f} dB/dec", "MATCH")
    iR = np.argmin(abs(r["R"] - 1))
    line("distance where R = 1 (start of distortion region)", "~60-100 m (Fig.5, Fig.8)", f"{r['d'][iR]:.0f} m", "APPROXIMATE")
    line("Fig.5 annotation drops 112.25->71.85->24.17->-33.82 dB", "-40.4, -47.7, -58.0 dB per step",
         f"eq.50 per decade from 1 m: {slope('lofree',1,10):.1f}, {slope('lofree',10,100):.1f}, {slope('lofree',100,1000):.1f}, {slope('lofree',1000,1e4):.1f}",
         "APPROXIMATE", "annotation distances not printed; decades assumed")
    line("LO-dressed fixed kappa slope", "-20 dB/dec", f"{slope('lod_fixed', 1, 1e5):.1f} dB/dec", "MATCH")
    line("LO-dressed fixed kappa vs conventional at 1 m", "slightly above (Fig.8)", f"{db(r['lod_fixed'][0]) - db(r['conv'][0]):+.1f} dB", "MISMATCH",
         "absolute level set by dimensionally inconsistent eq.(52); see OPEN_ISSUES H6")
    line("LO-dressed SQL - conventional", "~ +50 dB", f"{db(r['lod_sql'][0]) - db(r['conv'][0]):+.1f} dB", "MISMATCH", "T2 assumption (D)")
    k = np.argmax(r["lod_adapt"])
    line("adaptive kappa: peak position", "~50-100 m, then merges with fixed kappa", f"peak at {r['d'][k]:.0f} m, {db(r['lod_adapt'][k]):.1f} dB",
         "APPROXIMATE", "SNDR with THD (assumption D)")
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for key, lab, st in [("conv", "Conventional", "b--"), ("lod_fixed", "LO-dressed fixed kappa", "r-"),
                         ("lod_sql", "LO-dressed SQL", "r:"), ("lod_adapt", "LO-dressed adaptive kappa (SNDR)", "m-"),
                         ("lofree", "LO-free eq.(50)", "g-"), ("lofree_pen", "LO-free, G=penalty only", "g--"),
                         ("lofree_sql", "LO-free SQL", "g:")]:
        ax.semilogx(r["d"], db(r[key]), st, label=lab)
    ax.axvspan(r["d"][iR], r["d"][-1], color="pink", alpha=0.3, label="R<1")
    ax.set_ylim(-150, 300); ax.set_xlabel("distance (m)"); ax.set_ylabel("SNR (dB)"); ax.legend(fontsize=6)
    save(fig, "fig8_snr_vs_distance.png")
    # LO-free sensitivity eq. (51)
    fw = gamma_fwhm(); Aeff = M.A_eff_rydberg(fw)
    s2 = (P.D_resp * P.G_LNA) ** 2 * M.sigma2_qpn(Aeff, 2 / fw) + P.G_LNA ** 2 * M.sigma2_psn(P.P_in) + M.sigma2_tn("TIA")
    Emin = P.hbar * fw / P.mu_RF * (2 * P.Z0 * s2 / Aeff) ** 0.25
    line("LO-free sensitivity eq.(51)", "38.15 uV/cm/sqrtHz", f"{Emin * 1e4:.3g} (literal, 'uV/cm' if V/m*1e4) ; /sqrt(B): {Emin / np.sqrt(P.B) * 1e4:.3g}",
         "UNVERIFIABLE", "eq.(51) is not dimensionally a field/sqrt(Hz); see OPEN_ISSUES H6")
    return r


def mi():
    print("\n== Fig. 9: mutual information vs received power ==")
    fw = gamma_fwhm(); Aeff = M.A_eff_rydberg(fw)
    PRx = 10 ** ((np.linspace(-130, -10, 61) - 30) / 10)
    kap = M.kappa_analytic(M.Omega_LO_opt); Pdc = M.P0bar(M.Omega_LO_opt)
    snr_c = M.snr_conv(PRx)
    snr_l = M.snr_lodressed(PRx, fw, kap, Pdc)
    E = np.sqrt(2 * P.Z0 * PRx / Aeff)
    Om = P.mu_RF * E / P.hbar
    d_equiv = np.sqrt(P.P_Tx * P.G_Tx * Aeff / (4 * np.pi * PRx))
    GRy = np.array([_G_Ry(d, fw) for d in d_equiv])
    snr_f, _ = M.snr_lofree(d_equiv, fw, GRy)
    ad = []
    for o, prx in zip(Om, PRx):
        _, Pk, _, _ = M.harmonics(M.Omega_LO_opt, o, n_t=64, n_harm=6)
        ad.append(M.snr_lodressed(prx, fw, abs(Pk[0]) / o, Pdc, thd2=np.sum(np.abs(Pk[1:]) ** 2) / abs(Pk[0]) ** 2))
    ad = np.array(ad)
    I_c, I_l, I_a = M.mi_lodressed_bits(snr_c), M.mi_lodressed_bits(snr_l), M.mi_lodressed_bits(ad)
    I_l_lit = M.mi_lodressed_bits(snr_l, literal=True)
    I_f = M.mi_lofree_bits(snr_f)
    i30 = np.argmin(abs(10 * np.log10(PRx * 1e3) + 30))
    line("LO-dressed fixed kappa MI at -30 dBm", "~20 bit/s/Hz (Fig.9)", f"{I_l[i30]:.1f} (log2 e) / {I_l_lit[i30]:.1f} (literal x ln2)", "UNVERIFIABLE",
         "eq.(60) prints 'ln 2'; Rayleigh ergodic capacity needs log2(e) -> OPEN_ISSUES H7")
    line("ordering LO-dressed > conventional at low power", "yes", f"{bool(np.all(I_l[:20] >= I_c[:20]))}", "MATCH" if np.all(I_l[:20] >= I_c[:20]) else "MISMATCH")
    k = np.argmax(I_a)
    line("adaptive kappa MI collapses beyond a threshold", "yes, ~ -40 dBm", f"max at {10 * np.log10(PRx[k] * 1e3):.0f} dBm then drops to {I_a[-1]:.2f}",
         "APPROXIMATE")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    x = 10 * np.log10(PRx * 1e3)
    ax.semilogy(x, I_l, "r-", label="LO-dressed fixed kappa"); ax.semilogy(x, I_a, "m:", label="LO-dressed adaptive")
    ax.semilogy(x, I_c, "b--", label="Conventional"); ax.semilogy(x, np.maximum(I_f, 1e-3), "g-", label="LO-free (eq.59)")
    ax.set_ylim(1e-2, 60); ax.set_xlabel("P_Rx (dBm)"); ax.set_ylabel("MI (bit/s/Hz)"); ax.legend(fontsize=7)
    save(fig, "fig9_mutual_information.png")


def ser():
    print("\n== Fig. 10: SER vs received power ==")
    fw = gamma_fwhm(); Aeff = M.A_eff_rydberg(fw)
    x = np.linspace(-200, 0, 2001)
    PRx = 10 ** ((x - 30) / 10)
    kap = M.kappa_analytic(M.Omega_LO_opt); Pdc = M.P0bar(M.Omega_LO_opt)
    snr_c = M.snr_conv(PRx)
    snr_l = M.snr_lodressed(PRx, fw, kap, Pdc)
    snr_ls = M.snr_lodressed(PRx, fw, kap, Pdc, sql=True)
    def need(snr_arr, fn, M_):
        s = fn(M_, snr_arr)
        i = np.argmax(s < 1e-6)
        return x[i] if s[i] < 1e-6 else np.nan
    print("   P_Rx (dBm) needed for SER = 1e-6:")
    for k in [3, 4, 5, 6]:
        Mo = 2 ** k
        print(f"     log2M={k}: conv QAM {need(snr_c, M.ser_qam, Mo):7.1f} | LO-dressed QAM {need(snr_l, M.ser_qam, Mo):7.1f} | LO-dressed SQL {need(snr_ls, M.ser_qam, Mo):7.1f}")
    line("conventional, log2M=3..6", "~ -58..-48 dBm (read Fig.10a)", f"{need(snr_c, M.ser_qam, 8):.0f}..{need(snr_c, M.ser_qam, 64):.0f} dBm", "APPROXIMATE")
    line("internal consistency Fig.8 vs Fig.10a (conventional)", "Fig.8: 90 dB at P_Rx=-14.9 dBm -> floor -105 dBm; Fig.10a: SER 1e-6 (8QAM, ~18 dB) at ~-55 dBm -> floor ~-73 dBm",
         f"sim floor {-db(M.snr_conv(1e-3)) :.1f} dBm (consistent with Fig.8)", "MISMATCH", "paper Fig.8 and Fig.10a differ by ~30 dB; OPEN_ISSUES H8")
    line("LO-dressed advantage over conventional", "~35-40 dB (Fig.10a vs b)", f"{need(snr_c, M.ser_qam, 16) - need(snr_l, M.ser_qam, 16):.0f} dB", "MISMATCH",
         "inherits the absolute SNR offset of eq.(52)")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for k, st in zip([3, 4, 5, 6], ["-", "--", "-.", ":"]):
        ax.semilogy(x, M.ser_qam(2 ** k, snr_c), "b" + st); ax.semilogy(x, M.ser_qam(2 ** k, snr_l), "r" + st)
        ax.semilogy(x, M.ser_qam(2 ** k, snr_ls), "m" + st)
    ax.set_ylim(1e-10, 1.5); ax.set_xlim(-200, 0); ax.set_xlabel("P_Rx (dBm)"); ax.set_ylabel("SER")
    ax.set_title("blue conv, red LO-dressed, magenta SQL", fontsize=8)
    save(fig, "fig10_ser.png")


# --------------------------------------------------------------------------- #
# ARC check of the atomic parameters + re-run of the key numbers with ARC values
# --------------------------------------------------------------------------- #
def _variant(prm):
    """Key numbers of the 4-level model for an arbitrary atomic parameter set (dict)."""
    Op, Oc, g2, g3, g4 = prm["Op"], prm["Oc"], prm["g2"], prm["g3"], prm["g4"]
    kp_ = TWO_PI / prm["lambda_p"]
    const = dict(eps0=P.eps0, hbar=P.hbar)

    def rho(Om, Dc=0.0, full=False):
        H = M.nl.ladder_hamiltonian([Op, Oc, Om], [0.0, 0.0, -Dc, -Dc])
        c = [M.nl.decay_op(4, 1, 0, g2), M.nl.decay_op(4, 2, 1, g3), M.nl.decay_op(4, 3, 2, g4)]
        r = M.nl.steady_state(M.nl.liouvillian(H, c), check=False).rho
        return r if full else r[1, 0]

    def pout(Om):
        return P.P_in * np.exp(-kp_ * P.L * np.imag(M.nl.susceptibility(rho(Om), P.N0, prm["mu12"], Op, const)))

    Abar = g2 * Op / (g2 ** 2 + 2 * Op ** 2)
    Gam = Op * np.sqrt(2 * (Oc ** 2 + Op ** 2) / (2 * Op ** 2 + g2 ** 2))
    alpha = kp_ * P.L * 2 * P.N0 * prm["mu12"] ** 2 / (P.eps0 * P.hbar * Op) * Abar
    Om = np.linspace(0.05, 10, 400) * MHz
    p = np.array([pout(o) for o in Om])
    k_num = np.abs(np.gradient(p, Om))
    Dc = np.linspace(-30, 30, 1201) * MHz
    a = np.array([abs(np.imag(rho(0.0, d))) for d in Dc])
    half = a.min() + 0.5 * (a[0] - a.min())
    fw = Dc[a <= half].max() - Dc[a <= half].min()
    lo = Gam / np.sqrt(3)
    lam = Gam ** 2 / (Gam ** 2 + lo ** 2)
    P_dc = P.P_in * np.exp(-alpha * (1 - lam))
    kap = alpha * P_dc * abs(-2 * Gam ** 2 * lo / (Gam ** 2 + lo ** 2) ** 2)
    r_lo = rho(lo, full=True)
    return dict(alpha=alpha, lo=lo, lo_num=Om[np.argmax(k_num)], ratio=pout(0.2 * MHz) / pout(8 * MHz),
                fw=fw, kap=kap, P_dc=P_dc, eta_R=float(np.real(r_lo[2, 2] + r_lo[3, 3])))


def arc():
    print("\n== ARC 3.10.2: atomic parameters of the paper vs Alkali Rydberg Calculator ==")
    import arc_cs as A                      # shared-core/python/utils (on sys.path via harnessing/__init__)
    s1, s2, s3, s4 = (6, 0, .5), (6, 1, 1.5), (47, 2, 2.5), (48, 1, 1.5)
    ea0 = A.E_A0
    mu12_pi, mu_rf_pi = A.dipole(s1, .5, s2, .5), A.dipole(s3, .5, s4, .5)
    # the registry literals must be the live ARC values
    for name, live in (("arc_mu12", mu12_pi * ea0), ("arc_mu_RF", mu_rf_pi * ea0), ("arc_f_RF", A.freq(s3, s4)),
                       ("arc_gamma3", A.decay_rate(s3, 290)), ("arc_gamma4", A.decay_rate(s4, 290))):
        assert abs(P.REG[name]["value"] / live - 1) < 1e-5, name
    tab = A.dipole_table(s3, s4)
    line("mu_RF 47D5/2-48P3/2", "1443.459 e a0", f"{mu_rf_pi:.4f} e a0 = pi (m 1/2->1/2); full set {', '.join(f'{x:.1f}' for x in sorted({round(t[0], 1) for t in tab}))}",
         "MATCH", "the paper uses the pi-polarised sublevel dipole")
    line("mu12 6S1/2-6P3/2 ('p12 = (2.5 e a0)^2')", "2.5 e a0", f"{mu12_pi:.4f} e a0 (pi, same chain as mu_RF); sigma stretched "
         f"{A.dipole(s1, .5, s2, 1.5):.4f}; repo 4.5022 ~ reduced element {A.atom().getReducedMatrixElementJ(*s1, *s2) / np.sqrt(2):.4f} (Steck conv.)",
         "MATCH", "confirms reading p12 = mu12^2 (OPEN_ISSUES H2); the repo value is not a sublevel dipole")
    line("f_RF", "6.9 GHz", f"{A.freq(s3, s4) / 1e9:.5f} GHz", "APPROXIMATE", "rounded in the paper; BBR NEF changes by 0.7 %")
    line("gamma2/2pi (6P3/2)", "5.2 MHz", f"{A.decay_rate(s2) / TWO_PI / 1e6:.4f} MHz", "MATCH")
    line("gamma3/2pi, gamma4/2pi at 290 K", "3.9 / 1.7 kHz",
         f"{A.decay_rate(s3, 290) / TWO_PI:.0f} / {A.decay_rate(s4, 290) / TWO_PI:.0f} Hz (0 K: {A.decay_rate(s3, 0) / TWO_PI:.0f} / {A.decay_rate(s4, 0) / TWO_PI:.0f})",
         "MATCH", "paper values include black-body redistribution")
    line("lambda_p, lambda_c", "852 / 510 nm", f"{A.C / A.freq(s1, s2) * 1e9:.2f} / {A.C / A.freq(s2, s3) * 1e9:.2f} nm", "MATCH")
    w = P.d_probe / 2
    o_arc = A.rabi_from_power(P.P_in, w, mu12_pi * ea0)
    o_pap = A.rabi_from_power(P.P_in, w, P.mu12)
    line("Omega_p from P_in = 20.7 uW, 1/e^2 diameter 0.76 mm (Gaussian peak)", "8 MHz",
         f"{o_arc / MHz:.2f} MHz (ARC pi dipole) / {o_pap / MHz:.2f} MHz (paper e, a0, 2.5 e a0); flat top "
         f"{A.rabi_from_power(P.P_in, w, mu12_pi * ea0, 'flat_top') / MHz:.2f} MHz", "APPROXIMATE",
         "consistent within 6-8 %: the printed powers, beam size and pi chain belong together")
    Pc_need = (P.Omega_c / A.rabi_from_power(1.0, w, A.dipole(s2, .5, s3, .5) * ea0)) ** 2
    line("Omega_c = 1 MHz", "coupling power not given", f"needs {Pc_need * 1e3:.1f} mW in the same 0.76 mm beam (pi, "
         f"{A.dipole(s2, .5, s3, .5):.4f} e a0)", "UNVERIFIABLE", "plausible laboratory value")
    # blockade (Sec. IV-B): r_b = (|C6|/(hbar Gamma_EIT))^(1/6), Gamma_EIT = B = 100 kHz
    c6 = {mj: A.c6(s3, mj) for mj in (0.5, 2.5)}
    rb = {mj: A.blockade_radius(v, TWO_PI * P.B) for mj, v in c6.items()}
    rb_no2pi = {mj: A.blockade_radius(v, P.B) for mj, v in c6.items()}
    line("C6 of 47D5/2 (ARC, perturbative)", "not printed", ", ".join(f"m={mj}: {v:+.3f} GHz um^6" for mj, v in c6.items()),
         "INFO", "near a Foerster minimum (cf. Rb 60S ~ -139 GHz um^6)")
    line("blockade radius r_b(47D5/2), Gamma_EIT = 100 kHz", "~13 um", ", ".join(f"m={mj}: {rb[mj] * 1e6:.2f} um" for mj in rb) +
         f" (Gamma without 2pi: {max(rb_no2pi.values()) * 1e6:.2f} um)", "MISMATCH",
         "13 um would need |C6| ~ 5e2 GHz um^6; OPEN_ISSUES H9")
    v = {"paper (main results)": dict(mu12=P.mu12, g2=P.gamma2, g3=P.gamma3, g4=P.gamma4, lambda_p=P.lambda_p, Op=P.Omega_p, Oc=P.Omega_c),
         "ARC atomic data": dict(mu12=P.arc_mu12, g2=P.arc_gamma2, g3=P.arc_gamma3, g4=P.arc_gamma4, lambda_p=P.arc_lambda_p,
                                 Op=P.Omega_p, Oc=P.Omega_c),
         "ARC + Omega_p from 20.7 uW": dict(mu12=P.arc_mu12, g2=P.arc_gamma2, g3=P.arc_gamma3, g4=P.arc_gamma4,
                                            lambda_p=P.arc_lambda_p, Op=o_arc, Oc=P.Omega_c)}
    res = {k: _variant(p) for k, p in v.items()}
    print("   variant                         alpha   Gamma/sqrt3  argmax|dP/dO|  P(0.2)/P(8)  Gamma_FWHM  eta_R(LO,opt)")
    for k, r in res.items():
        print(f"   {k:30s} {r['alpha']:6.2f}  {r['lo'] / MHz:7.3f} MHz  {r['lo_num'] / MHz:7.3f} MHz  {r['ratio']:10.3g}  "
              f"{r['fw'] / MHz:6.2f} MHz  {r['eta_R']:.3e}")
    ra, r0 = res["ARC atomic data"], res["paper (main results)"]
    line("Omega_LO,opt numeric (QuTiP Fig.6a: 4.67 MHz) with ARC data", "4.67 MHz", f"{ra['lo_num'] / MHz:.2f} MHz (paper data {r0['lo_num'] / MHz:.2f})",
         "MISMATCH", "ARC does not resolve H3: alpha stays ~10x above the ~1.7 implied by Fig.6(a)")
    line("alpha implied by Fig.6(a)", "~1.7", f"{ra['alpha']:.1f} (ARC) vs {r0['alpha']:.1f} (paper data)", "MISMATCH")
    # LO-dressed SNR vs conventional at 1 m with the ARC variant (same noise model as snr())
    d = np.array([1.0])
    snr_c = M.snr_conv(M.P_rx_conv(d))[0]
    out = []
    for k, r in res.items():
        Aeff = M.A_eff_rydberg(r["fw"])
        s = M.snr_lodressed(M.flux(d) * Aeff, r["fw"], r["kap"], r["P_dc"])[0]
        out.append(f"{k}: {db(s) - db(snr_c):+.1f} dB")
    line("LO-dressed fixed-kappa SNR - conventional at 1 m", "slightly above (Fig.8)", "; ".join(out), "MISMATCH",
         "atomic data are not the cause of the ~55 dB gap (H6)")
    n_b = {mj: ra["eta_R"] * P.N0 * 4 * np.pi * rb[mj] ** 3 / 3 for mj in rb}
    line("N_b = eta_R N0 (4 pi r_b^3/3) with eta_R from the master equation", "0.02 << 1",
         f"eta_R = {ra['eta_R']:.2f} (rho33+rho44 at Omega_LO,opt); N_b = " + ", ".join(f"{x:.1f}" for x in n_b.values()), "MISMATCH",
         "printed eta_R <~ 3e-4 contradicts the model's own steady state (kHz Rydberg decay, no transit loss): "
         "the independent-atom assumption is not self-consistent; OPEN_ISSUES H9")

# --------------------------------------------------------------------------- #
# Fit track (approved by the user 2026-12-11): fit what the paper does not pin down, keep printed values,
# test the fitted set on numbers NOT used in the fit.  Printed (class A) values are only scanned to test
# whether ANY value could satisfy two figures at once (consistency test, not adopted).
# --------------------------------------------------------------------------- #
def fit():
    from scipy.optimize import brentq
    print("\n== Fit track: optical depth and noise-model choices fitted to the paper, out-of-sample tests ==")
    res = {}
    imchi = lambda om, dc=0.0: float(np.imag(M.chi(M.rho21(om, dc))))
    pout_s = lambda om, s, dc=0.0: P.P_in * np.exp(-M.kp * P.L * s * imchi(om, dc))
    # ---- F1. optical-depth scale s (alpha -> s alpha, i.e. N0 L -> s N0 L) from Fig. 6(a), two points ----
    tg = {0.2: 8.8e-6, 8.0: 3.5e-6}
    X = np.array([-M.kp * P.L * imchi(o * MHz) for o in tg])          # ln(P/P_in) = s X
    Y = np.log(np.array(list(tg.values())) / P.P_in)
    s_fit = float(X @ Y / (X @ X))
    s_two = Y / X
    line("F1 optical-depth scale s fitted to Fig.6(a) P_out(0.2 MHz), P_out(8 MHz) (2 targets, 1 parameter)", "s = 1 (printed N0, L)",
         f"s = {s_fit:.4f} (each point alone: {s_two[0]:.4f} / {s_two[1]:.4f}) -> alpha = {M.alpha * s_fit:.2f} (was {M.alpha:.2f})",
         "INFO", f"P_out = {pout_s(0.2 * MHz, s_fit):.2e} / {pout_s(8 * MHz, s_fit):.2e} W vs 8.8e-6 / 3.5e-6; "
         f"equivalent to L = {P.L * s_fit * 1e3:.2f} mm or N0 = {P.N0 * s_fit / 1e6:.3g} cm^-3")
    res["od_scale"] = s_fit
    # out of sample
    om = np.linspace(0.05, 15, 600) * MHz
    p = np.array([pout_s(o, s_fit) for o in om])
    k = np.argmax(np.abs(np.gradient(p, om)))
    line("OOS argmax |dP_out/dOmega| with fitted s", "4.67 MHz (QuTiP, Fig.6a)", f"{om[k] / MHz:.2f} MHz (s = 1: 1.31)", "INFO",
         "alpha -> 0 limit is Gamma/sqrt3 = 4.23 MHz, so 4.67 is out of reach for any s")
    Dc = np.linspace(-20, 20, 401) * MHz
    pmax = max(pout_s(o * MHz, s_fit, d) for o in (0, 1, 4, 8, 12) for d in Dc[::4])
    line("OOS Fig.3 P_out scale with fitted s", "z axis 0..1e-5 W", f"max {pmax:.2e} W (s = 1: ~7.6e-6)", "INFO")
    th = TWO_PI * np.arange(128) / 128
    pt = np.array([pout_s(abs(M.Omega_LO_opt + 0.5 * MHz * np.exp(1j * t)), s_fit) for t in th])
    F = np.fft.fft(pt) / 128
    line("OOS 2nd harmonic at Omega_LO,opt, Omega_RF = 0.5 MHz, fitted s", "vanishes", f"|P2|/|P1| = {abs(F[2]) / abs(F[1]):.3f} (s = 1: 0.199)",
         "INFO", "smaller alpha reduces, but does not remove, the exponential term")
    # ---- F2. consistency of the linewidth Gamma between Fig. 6(a) and Fig. 4 (scan of the printed Omega_p) ----
    G_of = lambda op: op * np.sqrt(2 * (P.Omega_c ** 2 + op ** 2) / (2 * op ** 2 + P.gamma2 ** 2))
    op_a = brentq(lambda op: G_of(op) / np.sqrt(3) - 4.67 * MHz, 0.1 * MHz, 100 * MHz)
    op_b = brentq(lambda op: M.eit_fwhm(n=1201, Omega_p=op)[0] - 2 * MHz, 0.5 * MHz, 8 * MHz)
    line("F2 Omega_p needed for argmax 4.67 MHz (Fig.6a, lower bound alpha -> 0)", "8 MHz printed", f">= {op_a / MHz:.2f} MHz", "INFO")
    line("F2 Omega_p needed for EIT FWHM = 2 MHz (Fig.4 dashed loci)", "8 MHz printed", f"{op_b / MHz:.2f} MHz", "INFO")
    line("F2 one Omega_p for both figures?", "-", f"no: {op_a / MHz:.2f} vs {op_b / MHz:.2f} MHz (factor {op_a / op_b:.1f})", "MISMATCH",
         "Fig.4 and Fig.6(a) imply different linewidths: not fixable by any single parameter value")
    # ---- F3. class-D noise-model choices vs the LO-dressed advantage (+35-40 dB, Fig.10a vs b) ----
    fw = gamma_fwhm()
    x = np.linspace(-220, 20, 2401)
    PRx = 10 ** ((x - 30) / 10)
    kap, Pdc = M.kappa_analytic(M.Omega_LO_opt), M.P0bar(M.Omega_LO_opt)
    def need(snr):
        sr = M.ser_qam(16, snr)
        i = np.argmax(sr < 1e-6)
        return x[i] if sr[i] < 1e-6 else np.nan
    d0, F0 = M.nef_ex.__defaults__, P.F_conv
    rows = []
    try:
        for mode in ("heterodyne", "homodyne"):
            for uh in (True, False):
                M.nef_ex.__defaults__ = (d0[0], d0[1], mode, uh)
                for t2n, T2 in (("2/Gamma", 2 / fw), ("1/Gamma", 1 / fw), ("1/gamma2", 1 / P.gamma2)):
                    for Fc in (1.0, 2.0, 4.0):
                        P.F_conv = Fc
                        a = need(M.snr_conv(PRx)) - need(M.snr_lodressed(PRx, fw, kap, Pdc, T2=T2))
                        rows.append((a, mode, uh, t2n, Fc, need(M.snr_conv(PRx))))
    finally:
        M.nef_ex.__defaults__, P.F_conv = d0, F0
    rows.sort(key=lambda r: abs(r[0] - 37.5))
    adv = np.array([r[0] for r in rows])
    line("F3 LO-dressed advantage over 24 class-D noise choices (theta mode, h/hbar, T2 rule, F_conv)", "+35..+40 dB",
         f"range {np.nanmin(adv):+.1f} .. {np.nanmax(adv):+.1f} dB; closest {rows[0][0]:+.1f} dB with {rows[0][1:5]}", "MISMATCH",
         "the gap is set by the dimensionally inconsistent eq.(52), not by the free choices (OPEN_ISSUES H6)")
    res["noise_choice"] = rows[0][1:5]
    np.save(os.path.join(OUT, "fit_params.npy"), res, allow_pickle=True)
    print("   fitted set saved to results/harnessing/fit_params.npy: " + ", ".join(f"{k}={v}" for k, v in res.items()))
    return res


ALL = dict(core=core, fig3=fig3, fig4=fig4, fig6=fig6, fig7=fig7, snr=snr, mi=mi, ser=ser, arc=arc, fit=fit)

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(ALL)):
        ALL[name]()
