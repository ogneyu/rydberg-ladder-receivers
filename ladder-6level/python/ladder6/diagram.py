"""Level diagram of the 6-level ladder and the role of each microwave step in the 4L/5L/6L architectures.

    cd python && python -m ladder6.diagram      ->  results/ladder6/level_diagram.png

Energies of the Rydberg manifold are drawn TO SCALE (GHz, ARC values from params.py); the optical part is not.
Capacity numbers in panel (b) are copied from results/ladder6/refine_log.txt and doppler_log.txt
(physical variant, B = 5 MHz, E = 1 mV/m); re-run `design refine doppler` to regenerate them.
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

from . import params as P

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "ladder6", "level_diagram.png")

COL = dict(probe="#8e1b1b", coupling="#2e8b3a", signal="#e07b00", aux="#2f6db5", dress="#7b4fb0", none="#d9d9d9",
           decay="#7f7f7f")


def _rydberg_y(E_ghz, E_min, E_max, y0=4.2, y1=9.0):
    return y0 + (E_ghz - E_min) / (E_max - E_min) * (y1 - y0)


def draw_levels(ax):
    f34, f45, f56 = P.f34 / 1e9, P.f45 / 1e9, P.f56 / 1e9
    E = {3: 0.0, 4: -f34, 5: -f34 - f45}
    E[6] = E[5] + f56
    y = {k: _rydberg_y(v, E[5], E[3]) for k, v in E.items()}
    y[1], y[2] = 0.0, 2.0
    x = {k: 2.0 * (k - 1) for k in range(1, 7)}
    hw = 0.62
    names = {1: "6S$_{1/2}$, m=1/2", 2: "6P$_{3/2}$, m=3/2", 3: "47D$_{5/2}$, m=5/2",
             4: "48P$_{3/2}$, m=3/2", 5: "48S$_{1/2}$, m=1/2", 6: "48P$_{1/2}$, m=−1/2"}
    g = P.gamma_ryd
    rate = {2: f"γ₂ = 2π·{P.gamma2 / P.TWO_PI / 1e6:.2f} MHz",
            3: f"Γ = 2π·{g[0] / P.TWO_PI / 1e3:.1f} kHz", 4: f"Γ = 2π·{g[1] / P.TWO_PI / 1e3:.1f} kHz",
            5: f"Γ = 2π·{g[2] / P.TWO_PI / 1e3:.1f} kHz", 6: f"Γ = 2π·{g[3] / P.TWO_PI / 1e3:.1f} kHz"}
    below = {1, 5}                               # name under the line (arrows leave/arrive from above)
    lab_dx = {4: 0.4}
    for k in range(1, 7):
        ax.plot([x[k] - hw, x[k] + hw], [y[k]] * 2, color="k", lw=2.4, solid_capstyle="butt")
        if k in below:
            ax.text(x[k], y[k] - 0.16, f"|{k}⟩ {names[k]}", ha="center", va="top", fontsize=9.5, weight="bold")
        else:
            ax.text(x[k] + lab_dx.get(k, 0.0), y[k] + 0.16, f"|{k}⟩ {names[k]}", ha="center", va="bottom", fontsize=9.5, weight="bold")
    # (x offset, y offset, ha) of each decay label, placed away from the arrows
    pos = {2: (0.75, -0.14, "left"), 3: (-hw - 0.12, 0.0, "right"), 4: (-0.05, -0.14, "right"),
           5: (0.0, -0.62, "center"), 6: (-0.25, -0.14, "left")}
    for k, s in rate.items():
        dx, dy, ha = pos[k]
        ax.text(x[k] + dx, y[k] + dy, s, ha=ha, va="center" if k == 3 else "top", fontsize=8, color=COL["decay"])

    def arrow(k, color, text, dx, dy, ha):
        a = FancyArrowPatch((x[k] + 0.45, y[k]), (x[k + 1] - 0.45, y[k + 1]), arrowstyle="<|-|>",
                            mutation_scale=13, color=color, lw=2.6, shrinkA=1, shrinkB=1)
        ax.add_patch(a)
        xm, ym = (x[k] + x[k + 1]) / 2, (y[k] + y[k + 1]) / 2
        ax.text(xm + dx, ym + dy, text, color=color, fontsize=8.8, ha=ha, va="center", weight="bold")

    arrow(1, COL["probe"], "probe 852 nm (σ⁺)\nΩp = 2π·10 MHz", 0.5, -0.15, "left")
    arrow(2, COL["coupling"], "coupling 510 nm (σ⁺)\nΩc = 2π·5.04 MHz", -0.3, 0.0, "right")
    arrow(3, "k", f"{f34:.3f} GHz ↓\nμ = {P.mu34 / P.E_A0:.0f} ea₀", 0.25, 0.62, "left")
    arrow(4, "k", f"{f45:.2f} GHz ↓\nμ = {P.mu45 / P.E_A0:.0f} ea₀", -0.3, 0.0, "right")
    arrow(5, "k", f"{f56:.2f} GHz ↑ (σ⁻)\nμ = {P.mu56 / P.E_A0:.0f} ea₀", 0.3, 0.0, "left")
    ax.annotate("", xy=(x[1] + 0.75, y[1] + 0.03), xytext=(x[2] - 0.05, y[2] - 0.05),
                arrowprops=dict(arrowstyle="->", color=COL["decay"], ls="--", lw=1.2))

    # fine-structure neighbour of |6>
    ax.plot([x[4] + hw, x[6] - hw], [y[4]] * 2, color="#b03030", lw=0.8, ls=":")
    ax.text(x[6] - 0.25, y[6] - 0.75, f"thấp hơn |4⟩ chỉ {f45 - f56:.2f} GHz\n(cấu trúc tinh tế 48P):\n"
            "cần phân cực σ⁻ thuần", fontsize=7.6, color="#b03030", ha="left", va="top")
    # to-scale bracket of the Rydberg manifold
    xb = 12.9
    ax.annotate("", xy=(xb, y[3]), xytext=(xb, y[5]), arrowprops=dict(arrowstyle="<->", color="#555", lw=1))
    ax.text(xb + 0.12, (y[3] + y[5]) / 2, f"{f34 + f45:.1f} GHz\n(đúng tỉ lệ)", fontsize=8, color="#555",
            va="center")
    ax.plot([-0.9, 14.0], [3.15, 3.15], color="#bbb", lw=0.8, ls=":")
    ax.text(4.2, 3.22, "↑ vùng Rydberg: đúng tỉ lệ    ↓ vùng quang: không tỉ lệ", fontsize=7.5, color="#888",
            ha="left", va="bottom")
    ax.text(4.2, 1.05, "Mọi mức Rydberg phân rã về |1⟩ (tốc độ ARC, 290 K).\n"
            f"Biến thể vật lý: thêm transit, mọi mức → |1⟩, γt = 2π·{P.gamma_transit / P.TWO_PI / 1e3:.0f} kHz.",
            fontsize=8.3, color="#444", va="center")
    ax.set_xlim(-1.0, 14.3)
    ax.set_ylim(-0.8, 9.9)
    ax.axis("off")
    ax.set_title("(a) Thang 6 mức Cs, trạng thái stretched (ARC 3.10.2)", fontsize=11, loc="left")


ROWS = [  # name, roles of steps 34 / 45 / 56, C* physical 5 MHz no Doppler, with Doppler (Mbit/s)
    ("4L", ("signal", None, None), 12.62, 4.79, "Harnessing"),
    ("5L", ("aux", "signal", None), 5.17, 0.58, "MC-RAQR"),
    ("6La", ("aux", "signal", "dress"), 5.17, 0.58, "5L + mức 6"),
    ("6Lb", ("aux", "aux", "signal"), 3.17, 0.31, "tín hiệu ở bậc trên"),
    ("5Lc", ("signal", "dress", None), 13.22, 4.93, "4L + mức 5"),
    ("6Lc", ("signal", "dress", "dress"), 13.31, 4.75, "4L + mức 5, 6"),
    ("6Ld", ("signal", "aux", "signal"), None, None, "hai băng"),
]
LABEL = dict(signal="TÍN HIỆU\n+ LO", aux="AUX", dress="dressing")


def draw_roles(ax):
    cols = ["47D–48P\n6.945 GHz", "48P–48S\n37.37 GHz", "48S–48P$_{1/2}$\n34.93 GHz"]
    cw, rh, x0 = 1.25, 0.82, 1.3
    for j, c in enumerate(cols):
        ax.text(x0 + j * cw + cw / 2, 0.1, c, ha="center", va="center", fontsize=8.5)
    ax.text(x0 + 3 * cw + 0.85, 0.1, "C* (Mbit/s)\nkhông / có Doppler", ha="center", va="center", fontsize=8.5)
    for i, (name, roles, c0, cd, note) in enumerate(ROWS):
        y = -i * rh - 0.35
        ax.text(0.0, y - rh / 2, name, ha="left", va="center", fontsize=11, weight="bold")
        ax.text(0.0, y - rh / 2 - 0.27, note, ha="left", va="center", fontsize=7.2, color="#555")
        for j, r in enumerate(roles):
            fc = COL[r] if r else COL["none"]
            ax.add_patch(plt.Rectangle((x0 + j * cw + 0.04, y - rh + 0.05), cw - 0.08, rh - 0.1, fc=fc,
                                       ec="none", alpha=0.9 if r else 0.35))
            if r:
                ax.text(x0 + j * cw + cw / 2, y - rh / 2, LABEL[r] if not (name == "6Ld" and r == "signal")
                        else ("băng A\n+ LO_A" if j == 0 else "băng B\n+ LO_B"),
                        ha="center", va="center", fontsize=7.8, color="white", weight="bold")
        txt = f"{c0:.2f} / {cd:.2f}" if c0 is not None else "mỗi băng còn\n22–36 %"
        ax.text(x0 + 3 * cw + 0.85, y - rh / 2, txt, ha="center", va="center", fontsize=9,
                weight="bold" if name in ("5Lc", "6Lc", "4L") else "normal")
        if i in (1, 4, 6):
            ax.plot([-0.1, x0 + 3 * cw + 1.7], [y + 0.02] * 2, color="#999", lw=0.7)
    ax.text(0.0, -len(ROWS) * rh - 0.55,
            "C*: dung lượng tối ưu riêng từng kiến trúc, biến thể vật lý (transit, cell 1 cm),\n"
            "B = 5 MHz, E = 1 mV/m, giới hạn shot noise. Có Doppler: tính lại tại điểm tối ưu không Doppler\n"
            "(chưa tối ưu lại, nên là cận dưới). Nguồn: results/ladder6/refine_log.txt, doppler_log.txt.",
            fontsize=7.3, color="#444", va="top")
    ax.set_xlim(-0.2, x0 + 3 * cw + 1.8)
    ax.set_ylim(-len(ROWS) * rh - 1.6, 0.6)
    ax.axis("off")
    ax.set_title("(b) Vai trò từng bậc vi ba trong mỗi kiến trúc", fontsize=11, loc="left")


def main():
    fig, (a, b) = plt.subplots(1, 2, figsize=(15.5, 7.4), gridspec_kw=dict(width_ratios=[1.55, 1]))
    draw_levels(a)
    draw_roles(b)
    fig.tight_layout()
    fig.savefig(os.path.abspath(OUT), dpi=160)
    print("saved", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
