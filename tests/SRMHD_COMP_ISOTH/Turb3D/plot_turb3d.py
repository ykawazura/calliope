"""Plot the native signed mass-drift histories of the matched 16 T_A runs."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def plot(data, output):
    with np.load(data, allow_pickle=False) as histories:
        time, log, split = (histories[key] for key in ("time", "log", "strang_D"))

    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "mathtext.fontset": "stix",
        "font.size": 9.0,
        "axes.labelsize": 10.0,
        "axes.titlesize": 10.0,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "path.simplify": False,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.22, 2.42), layout="constrained",
                                    sharex=True)
    log_style = {"color": "#31527a", "linewidth": 1.5}
    split_style = {"color": "#a34b2e", "linewidth": 1.5, "linestyle": "--"}
    left.plot(time, 100 * log, label="Logarithmic diffusion", **log_style)
    left.plot(time, 100 * split, label="Split diffusion", **split_style)
    left.legend(loc="lower left")
    left.set_yticks([-4, -3, -2, -1, 0], labels=["−4", "−3", "−2", "−1", "0"])
    left.set_ylim(-4.65, 0.35)
    left.set_ylabel(r"$\Delta M/M_0$ (%)")

    right.plot(time, 1e9 * split, **split_style)
    right.set_yticks([-6, -4, -2, 0], labels=["−6", "−4", "−2", "0"])
    right.set_ylim(-7.55, 0.55)
    right.set_ylabel(r"$\Delta M/M_0$ ($10^{-9}$)")

    for axis, panel in zip((left, right), ("(a)", "(b)")):
        axis.set_title(panel, loc="left", fontweight="bold")
        axis.set_xticks([0, 4, 8, 12, 16])
        axis.set_xlim(0, 16)
        axis.set_xlabel(r"$t/T_A$")
        axis.axhline(0, color="#b5b5b5", linewidth=0.75, zorder=0)
        axis.tick_params(direction="out", length=3.0)

    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "figdata/mass_history.npz")
    parser.add_argument("--output", type=Path, default=HERE / "fig/srmhd_driven_mass.pdf")
    args = parser.parse_args()
    plot(args.data, args.output)
