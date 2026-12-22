"""Figures of ladder6.noise: SER versus field with the full noise, noise budget, E_req versus laser linewidth."""
import os

import numpy as np

from . import noise as N
from . import ser as S
from .ser_plot import COL, MK, LAB, NAME, INK, INK2, _style, _save
from .design import plt

B = N.B_MAIN
LO = -200


def _grid_style(ax, log_y=True):
    ax.grid(True, which="major", color="#e6e6e6", lw=0.7)
    ax.set_axisbelow(True)
    for k in ("top", "right"):
        ax.spines[k].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)


def fig_ser():
    o_sh, o_fu = S._opt()[B], N._nopt()["full_d"][B]
    r = np.load(os.path.join(S.OUT, "noise_mc.npy"), allow_pickle=True).item()
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.6), sharey=True)
    E = np.logspace(np.log10(3e-4), np.log10(3), 400)
    for ax, m in zip(axs, (4, 16)):
        _style(ax)
        for k in COL:
            kf, Nn, Dr = N.model_terms(k, o_sh[k][1], B, "shot")
            ax.plot(E * 1e3, S.ser_qam(m, N.sinr_post(kf, Nn, Dr, B, E)), "--", color=COL[k], lw=1.3)
            kf, Nn, Dr = N.model_terms(k, o_fu[k][1], B, "full_d")
            ax.plot(E * 1e3, S.ser_qam(m, N.sinr_post(kf, Nn, Dr, B, E)), "-", color=COL[k], lw=1.6, alpha=0.6)
            d = r[(k, B, m)]
            ax.plot(d["E"] * 1e3, np.where(d["ser"] > 0, d["ser"], np.nan), MK[k], color=COL[k], ms=7, mec="white", mew=0.8,
                    label=LAB[k])
        ax.plot([], [], "--", color=INK2, lw=1.3, label="dashed: shot noise, linear (old study, its optimum)")
        ax.plot([], [], "-", color=INK2, lw=1.6, label="solid: full noise + distortion, formula (re-optimised)")
        ax.plot([], [], "o", color=INK2, ms=6, label="markers: full noise, full atomic simulation (RK4)")
        ax.set_xscale("log")
        ax.set_xlim(0.4, 3000)
        ax.minorticks_off()
        ax.set_xlabel("rms signal field E (mV/m)", color=INK, fontsize=9)
        ax.set_title(NAME[m], color=INK, fontsize=11)
    axs[0].set_ylabel("SER", color=INK, fontsize=10)
    h, l = axs[0].get_legend_handles_labels()
    fig.suptitle(f"SER versus signal field: shot noise only vs full noise (laser linewidth {N.P.linewidth / 1e3:g} kHz), "
                 f"B = {B / 1e6:g} MHz, atoms at rest", color=INK, fontsize=11.5)
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0.11, 1, 0.99))
    _save(fig, "ser_vs_field_fullnoise.png")


def fig_models():
    """E_req of every architecture under the four noise models (each re-optimised), B = 5 MHz."""
    o = {"shot": S._opt(), **N._nopt()}
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    _grid_style(ax)
    modes = list(N.MODES)
    for j, k in enumerate(COL):
        y = np.arange(len(modes)) + (j - (len(COL) - 1) / 2) * 0.13
        e = np.array([10 ** (o[m][B][k][0] / 20) if o[m][B][k][0] < 99 else np.nan for m in modes])
        ax.plot(e, y, MK[k], color=COL[k], ms=8, mec="white", mew=0.8, ls="none", label=LAB[k])
        ax.plot(np.where(np.isnan(e), 250.0, np.nan), y, MK[k], color=COL[k], ms=8, mfc="white", mew=1.4, ls="none")
    ax.axvline(200, color="#bbbbbb", lw=0.8)
    ax.text(210, -0.45, "unreachable", color=INK2, fontsize=8)
    ax.set_xlim(3, 320)
    ax.set_yticks(range(len(modes)), [N.MODES[m] for m in modes])
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("rms field for 16-QAM SER = 1e-3 (mV/m), each architecture re-optimised per model", color=INK, fontsize=9)
    ax.set_title(f"Required field under four noise models, B = {B / 1e6:g} MHz (lower = better)", color=INK, fontsize=11)
    ax.legend(fontsize=8, frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.42), ncol=3)
    fig.tight_layout()
    _save(fig, "ereq_noise_models.png")


def fig_budget():
    o_sh, o_fu = S._opt()[B], N._nopt()["full_d"][B]
    groups = list(N.GROUPS)
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    ks = list(COL)
    for ax, (o, title) in zip(axs, ((o_sh, "at the shot-noise optimum"), (o_fu, "re-optimised: full noise + distortion"))):
        _grid_style(ax)
        for j, k in enumerate(ks):
            kf, tm = N.evaluate(k, o[k][1], B)
            ir = N.input_referred(kf, tm)
            y = np.arange(len(groups)) + (j - (len(ks) - 1) / 2) * 0.13
            v = np.array([ir[g] for g in groups])
            db = 10 * np.log10(np.maximum(v, 1e-300))
            low = (db < LO) & (v > 0)                                   # below the axis: open marker at the edge
            ax.plot(np.where(db >= LO, db, np.nan), y, MK[k], color=COL[k], ms=7, mec="white", mew=0.8, ls="none",
                    label=LAB[k])
            ax.plot(np.where(low, LO + 1.5, np.nan), y, MK[k], color=COL[k], ms=7, mfc="white", mew=1.4, ls="none")
        ax.set_yticks(range(len(groups)), groups)
        ax.invert_yaxis()
        ax.set_xlim(LO, -80)
        ax.text(0.01, 0.01, f"open marker: below {LO} dB", transform=ax.transAxes, color=INK2, fontsize=7.5)
        ax.set_xlabel("input-referred noise, band average (dB re 1 (V/m)²/Hz)", color=INK, fontsize=9)
        ax.set_title(title, color=INK, fontsize=11)
    h, l = axs[0].get_legend_handles_labels()
    fig.suptitle(f"Noise budget per source, referred to the signal field, B = {B / 1e6:g} MHz "
                 f"(higher = worse; 16-QAM SER 1e-3 needs E²/B about 17.6 dB above the total)", color=INK, fontsize=11)
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 0.98))
    _save(fig, "noise_budget.png")


def fig_linewidth():
    r = np.load(os.path.join(S.OUT, "noise_sweep.npy"), allow_pickle=True).item()
    sh = S._opt()[B]
    lw = np.array(sorted(r))
    TOP = 600.0                                                   # row of the "unreachable" markers (mV/m)
    fig, ax = plt.subplots(figsize=(7.8, 5.4))
    _grid_style(ax)
    for j, k in enumerate(COL):
        c = np.array([r[w][k][0] for w in lw])
        e = np.where(c < 99, 10 ** (c / 20), np.nan)
        ax.plot(lw / 1e3, e, "-" + MK[k], color=COL[k], lw=2, ms=7, mec="white", mew=0.8, label=LAB[k])
        un = c >= 99
        ax.plot(lw[un] / 1e3 * 1.12 ** (j - 2), np.full(un.sum(), TOP), MK[k], color=COL[k], ms=7, mfc="white", mew=1.4, ls="none")
        ax.axhline(10 ** (sh[k][0] / 20), color=COL[k], lw=1, ls=":")
    ax.axhline(TOP / 1.6, color="#bbbbbb", lw=0.8)
    ax.text(0.08, TOP * 1.25, "open markers: target unreachable (16-QAM SER 1e-3, RK4-checked)", color=INK2, fontsize=8)
    ax.plot([], [], ":", color=INK2, lw=1, label="dotted: shot noise only, linear")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(2, TOP * 2)
    ax.set_xlabel("probe and coupling laser linewidth (kHz)", color=INK, fontsize=9)
    ax.set_ylabel("rms field for 16-QAM SER = 1e-3 (mV/m)", color=INK, fontsize=9)
    ax.set_title(f"Required field vs laser linewidth, full noise + distortion, re-optimised, B = {B / 1e6:g} MHz", color=INK, fontsize=10.5)
    ax.legend(fontsize=8, frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.62))
    fig.tight_layout()
    _save(fig, "ereq_vs_linewidth.png")


def plot():
    fig_budget()
    fig_models()
    if os.path.exists(os.path.join(S.OUT, "noise_mc.npy")):
        fig_ser()
    if os.path.exists(os.path.join(S.OUT, "noise_sweep.npy")):
        fig_linewidth()
