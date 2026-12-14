from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


OUTPUT_DIR = Path(__file__).resolve().parent / "generated"
TEXT_WIDTH_MM = 177.0
TARGET_WIDTH_FRACTION = 0.30
BASE_FIGURE_SIZE = (3.35, 2.65)
EPS_DPI = 72


def target_figure_size() -> tuple[float, float]:
    width_in = TEXT_WIDTH_MM * TARGET_WIDTH_FRACTION / 25.4
    aspect_ratio = BASE_FIGURE_SIZE[1] / BASE_FIGURE_SIZE[0]
    height_in = width_in * aspect_ratio
    return width_in, height_in


def configure_style() -> None:
    plt.rcParams.update(
        {
            # Match the sans-serif body text used by the Copernicus manuscript.
            # Use Matplotlib's bundled face directly: some system fonts (notably
            # Arial on Windows) lose their glyphs during EPS-to-PDF conversion.
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "font.size": 8,
            "axes.labelsize": 8,
            "axes.titlesize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "lines.linewidth": 1.6,
            "axes.linewidth": 0.8,
            "mathtext.fontset": "cm",
            "ps.fonttype": 42,
        }
    )


def style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3.0, width=0.8)


def plot_czm(output_path: Path) -> None:
    u0 = 0.05
    uc = 1.0
    ft = 1.0
    history_opening = 0.62

    u = np.array([0.0, u0, uc])
    tau = np.array([0.0, ft, 0.0])
    u_soft = np.linspace(u0, uc, 200)
    tau_soft = ft * (1.0 - (u_soft - u0) / (uc - u0))
    tau_history = ft * (1.0 - (history_opening - u0) / (uc - u0))

    fig, ax = plt.subplots(figsize=target_figure_size())
    fig.subplots_adjust(left=0.22, bottom=0.24, right=0.98, top=0.98)
    ax.fill_between(u_soft, 0.0, tau_soft, color="0.88", zorder=1)
    ax.plot(u, tau, color="black", zorder=2)

    dash_style = (0, (4, 3))
    ax.axvline(u0, color="0.45", linestyle=dash_style, linewidth=0.9)
    ax.hlines(
        ft,
        xmin=0.0,
        xmax=u0,
        color="0.45",
        linestyle=dash_style,
        linewidth=0.9,
    )
    ax.plot(
        [0.0, history_opening],
        [0.0, tau_history],
        color="black",
        linestyle=dash_style,
        linewidth=0.9,
        zorder=2,
    )
    ax.text(
        u0 + 0.55 * (uc - u0),
        0.24 * ft,
        r"$G_\mathrm{c}$",
        ha="center",
        va="center",
    )
    ax.text(
        0.15,
        0.26,
        "unloading",
        ha="left",
        va="center",
        rotation=27,
    )

    ax.set_xlim(0.0, 1.08 * uc)
    ax.set_ylim(0.0, 1.08 * ft)
    ax.set_xlabel(r"$[\![\mathbf{u}]\!] \cdot \mathbf{n}$")
    ax.set_ylabel(r"Cohesive traction, $\tau_n$")

    # The y-axis already labels the origin.  Omitting a second zero prevents it
    # from colliding with u_0 when the panel is reduced to manuscript size.
    ax.set_xticks([u0, uc])
    ax.set_xticklabels([r"$u_0$", r"$u_c$"])
    ax.set_yticks([0.0, ft])
    ax.set_yticklabels([r"$0$", r"$f_\mathrm{t}$"])

    style_axes(ax)
    fig.savefig(output_path, format="eps", dpi=EPS_DPI)
    plt.close(fig)


def plot_saturation(output_path: Path) -> None:
    p_ref = 1.0
    s0 = 0.02

    p = np.linspace(-4.0 * p_ref, 4.0 * p_ref, 600)
    sw = s0 + (1.0 - s0) * np.exp(2*p / p_ref) / (1.0 + np.exp(2*p / p_ref))

    fig, ax = plt.subplots(figsize=target_figure_size())
    fig.subplots_adjust(left=0.24, bottom=0.24, right=0.98, top=0.98)
    ax.plot(p, sw, color="black")

    dash_style = (0, (4, 3))
    for value in (-p_ref, 0.0, p_ref):
        ax.axvline(value, color="0.45", linestyle=dash_style, linewidth=0.9)

    ax.set_xlim(-4.0 * p_ref, 4.0 * p_ref)
    ax.set_ylim(0.0, 1.02)
    ax.set_xlabel(r"Pressure, $p$")
    ax.set_ylabel(r"Water saturation, $S_\mathrm{w}$")

    ax.set_xticks([-p_ref, 0.0, p_ref])
    ax.set_xticklabels([r"$-p_\mathrm{ref}$", r"$0$", r"$p_\mathrm{ref}$"])
    ax.set_yticks([s0, 1.0])
    ax.set_yticklabels([r"$S_0$", r"$1$"])

    text_box = {
        "boxstyle": "square,pad=0.2",
        "facecolor": "white",
        "edgecolor": "black",
        "linewidth": 0.7,
    }
    ax.text(
        -2.4 * p_ref,
        0.5,
        "dry",
        ha="center",
        va="center",
        bbox=text_box,
    )
    ax.text(
        2.4 * p_ref,
        0.50,
        "water-filled",
        ha="center",
        va="center",
        bbox=text_box,
    )

    style_axes(ax)
    fig.savefig(output_path, format="eps", dpi=EPS_DPI)
    plt.close(fig)


def main() -> None:
    OUTPUT_DIR.mkdir(exist_ok=True)
    configure_style()
    plot_czm(OUTPUT_DIR / "Fig2b.eps")
    plot_saturation(OUTPUT_DIR / "Fig2c.eps")


if __name__ == "__main__":
    main()
