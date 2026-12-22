"""Figures of ladder6.ser: SER/BER versus post-equaliser SNR and SER versus signal field."""
import os

import numpy as np

from . import ser as S
from .design import plt

COL = {"4L": "#257de0", "5L": "#f47230", "5Lc": "#00b894", "6Lb": "#f2a600", "6Lc": "#ee7fac"}
MK = {"4L": "o", "5L": "s", "5Lc": "^", "6Lb": "D", "6Lc": "v"}
LAB = {"4L": "4L (4 levels)", "5L": "5L (MC-RAQR); 6La is identical", "5Lc": "5Lc (4L + dressing)",
       "6Lb": "6Lb (6 levels, top step)", "6Lc": "6Lc (4L + 2 dressings)"}
NAME = {4: "QPSK", 16: "16-QAM", 64: "64-QAM"}
INK, INK2 = "#191919", "#666666"
FLOOR = 1e-5


def _style(ax):
    ax.grid(True, which="major", color="#e6e6e6", lw=0.7)
    ax.set_axisbelow(True)
    for k in ("top", "right"):
        ax.spines[k].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.set_yscale("log")
    ax.set_ylim(FLOOR, 1)


def _save(fig, name):
    fig.savefig(os.path.join(S.OUT, name), dpi=160, facecolor="white")
    plt.close(fig)
    print(f"   -> results/ladder6/{name}")


def plot():
    r = np.load(os.path.join(S.OUT, "ser_mc.npy"), allow_pickle=True).item()
    B = S.B_MAIN
    fig, axs = plt.subplots(2, 3, figsize=(12, 7.6), sharey=True)
    for c, m in enumerate(S.MODS):
        xs = np.linspace(-1, 27, 400)
        for row, (key, fn) in enumerate((("ser", S.ser_qam), ("ber", S.ber_qam))):
            ax = axs[row, c]
            _style(ax)
            ax.plot(xs, fn(m, 10 ** (xs / 10)), color=INK, lw=2, label="formula (linear receiver)", zorder=2)
            for k in COL:
                d = r[(k, B, m)]
                x = 10 * np.log10(d["snr"])
                ax.plot(x, np.where(d["lin_" + key] > 0, d["lin_" + key], np.nan), "x", color=INK2, ms=5, zorder=3,
                        label="simulation, linear response" if k == "4L" else None)
                ax.plot(x, np.where(d[key] > 0, d[key], np.nan), "-" + MK[k], color=COL[k], lw=2, ms=6, mec="white", mew=0.8,
                        label="full atomic simulation, " + LAB[k], zorder=4)
            x = 10 * np.log10(r[("4L", B, m)]["snr"])
            ax.set_xlim(np.floor(x.min()) - 1, np.ceil(x.max()) + 1)
            ax.set_xlabel("SNR after equaliser, shot noise only (dB)", color=INK, fontsize=9)
            if c == 0:
                ax.set_ylabel(key.upper(), color=INK, fontsize=10)
            if row == 0:
                ax.set_title(NAME[m], color=INK, fontsize=11)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.suptitle(f"SER and BER versus SNR, B = {B / 1e6:g} MHz, atoms at rest", color=INK, fontsize=12)
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0.09, 1, 0.99))
    _save(fig, "ser_vs_snr.png")

    o = S._opt()
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
    for ax, m in zip(axs, (4, 16)):
        _style(ax)
        E = np.logspace(np.log10(3e-4), np.log10(4e-2), 300)
        for k in COL:
            kf = S.kE_fast(k, o[B][k][1], S._grid(B))
            g = 4 * S.P.photon_flux * kf ** 2 / B
            snr = 1 / np.mean(1 / (1 + g[None] * E[:, None] ** 2), axis=1) - 1
            ax.plot(E * 1e3, S.ser_qam(m, snr), "--", color=COL[k], lw=1.4)
            d = r[(k, B, m)]
            ax.plot(d["E"] * 1e3, np.where(d["ser"] > 0, d["ser"], np.nan), "-" + MK[k], color=COL[k], lw=2, ms=6, mec="white",
                    mew=0.8, label=LAB[k])
        ax.plot([], [], "--", color=INK2, lw=1.4, label="dashed: linear receiver, shot noise only")
        ax.plot([], [], "-", color=INK2, lw=2, label="solid: full atomic simulation")
        ax.set_xscale("log")
        ax.set_xlim(0.4, 30)
        ax.set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
        ax.minorticks_off()
        ax.set_xlabel("rms signal field E (mV/m)", color=INK, fontsize=9)
        ax.set_title(NAME[m], color=INK, fontsize=11)
    axs[0].set_ylabel("SER", color=INK, fontsize=10)
    h, l = axs[0].get_legend_handles_labels()
    fig.suptitle(f"SER versus signal field, B = {B / 1e6:g} MHz, atoms at rest", color=INK, fontsize=12)
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0.1, 1, 0.99))
    _save(fig, "ser_vs_field.png")
