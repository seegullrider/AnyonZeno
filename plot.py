from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np


ROOT = Path(__file__).resolve().parent
AUTHOR = ROOT / "author"
RESULTS = ROOT / "results"
PERIOD = 2 * np.pi
COLORS = ["#007f87", "#399367", "#33415c", "#7946a8", "#bc3484"]

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.23, "figure.dpi": 160,
})


def author(name):
    return np.loadtxt(AUTHOR / f"{name}.dat")


def result(name):
    return np.loadtxt(RESULTS / f"{name}.csv", delimiter=",", skiprows=1)


def save(fig, name):
    fig.savefig(RESULTS / f"{name}.png", dpi=180)
    fig.savefig(RESULTS / f"{name}.svg")
    plt.close(fig)


def fig3():
    fig = plt.figure(figsize=(11, 9.1), layout="constrained")
    outer = fig.add_gridspec(2, 2, height_ratios=[1.25, 1])
    for j, label in enumerate("ab"):
        color = ["#007f9b", "#c05a37"][j]
        inner = outer[0, j].subgridspec(2, 1, hspace=0.03)
        top = fig.add_subplot(inner[0])
        bottom = fig.add_subplot(inner[1], sharex=top)
        t, g = author(f"fig3{label}").T
        top.plot(t * 0.2, g / 3, color=color, lw=0.8)
        top.set_title(f"Fig. 3{label}   " + [r"$\Phi_{AB}=7\pi/6$", r"$\Phi_{AB}=7\pi/4$"][j], loc="left")
        top.text(0.98, 0.65 if j == 0 else 0.92, "Mross data", transform=top.transAxes, ha="right", va="top")
        t, g = result(f"fig3_{j}_trace").T
        bottom.plot(t / PERIOD, g / 3, color=color, lw=0.8)
        bottom.text(0.98, 0.65 if j == 0 else 0.92, "Independent trajectory", transform=bottom.transAxes, ha="right", va="top")
        bottom.set(xlabel=r"$t\,[2\pi/\Omega]$", xlim=(0, 1000))
        for ax in (top, bottom):
            ax.set(ylim=(0, 0.36), ylabel=r"$G\,[e^2/h]$")
        top.tick_params(labelbottom=False)
    ax = fig.add_subplot(outer[1, 0])
    hist = result("fig3_hist")
    ax.grid(False)
    ax.pcolormesh(hist[:, 0], np.linspace(0.005, 0.995, 100) / 3, hist[:, 3:].T,
                  shading="nearest", cmap="Blues", norm=PowerNorm(0.45), rasterized=True)
    ref = author("fig3c").reshape(100, 120, 3)
    peak = (ref[:, :, 2] > np.roll(ref[:, :, 2], 1, axis=0)) & (ref[:, :, 2] > np.roll(ref[:, :, 2], -1, axis=0))
    for index in range(120):
        local = np.flatnonzero(peak[:, index])
        best = local[np.argsort(ref[local, index, 2])[-2:]]
        strong = best[ref[best, index, 2] > 2e7]
        ax.plot(ref[strong, index, 0] * PERIOD / 120, ref[strong, index, 1] / 3,
                "k.", ms=2, label="Mross peak bins" if index == 0 else None)
    ax.plot(hist[:, 0], hist[:, 1:3] / 3, lw=0.8, color="#db643d", alpha=0.8)
    ax.set(title="Fig. 3c   Conductance histogram", xlabel=r"$\Phi_{AB}$",
           ylabel=r"$G\,[e^2/h]$", xlim=(0, PERIOD))
    ax.set_xticks(np.arange(5) * np.pi / 2, ["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax.legend(loc="upper right", fontsize=8)
    ax = fig.add_subplot(outer[1, 1])
    for j, label in enumerate("ab"):
        color = ["#007f9b", "#c05a37"][j]
        for i in range(1, 6):
            t, c = author(f"fig3d_{label}{i}").T
            ax.plot(t * 0.1, np.where(c > 0, c / 9, np.nan), color=color, alpha=0.23, lw=0.8)
        t, c, stderr, exact = result(f"fig3_{j}_acf").T
        ax.plot(t / PERIOD, np.where(c > 0, c / 9, np.nan), color=color, lw=1.4,
                label=f"Trajectory mean ({label})")
        ax.fill_between(t / PERIOD, np.maximum((c - stderr) / 9, 1e-12), (c + stderr) / 9,
                        color=color, alpha=0.16)
        ax.plot(t / PERIOD, exact / 9, "--", color="#262626", lw=1,
                label="Exact channel" if j == 0 else None)
    ax.set(title="Fig. 3d   Conductance autocovariance", xlabel=r"$\Delta t\,[2\pi/\Omega]$",
           ylabel=r"$C(\Delta t)\,[e^4/h^2]$", yscale="log", ylim=(1e-6, 4e-2), xlim=(0, 100))
    ax.legend(loc="upper right", fontsize=8)
    save(fig, "figure3")


def fig4():
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8), layout="constrained")
    ax = axs[0, 0]
    calc = result("fig4a")
    for j, n in enumerate((1000, 500)):
        theta, tau, err = author(f"fig4a_{n}").T
        ax.errorbar(theta, tau, yerr=err, fmt=".", color=COLORS[j], ms=5)
        ax.plot(calc[:, 0], calc[:, j + 1] / PERIOD, color=COLORS[j],
                label=rf"$T_{{scatter}}/(2\pi/\Omega)=1/{n}$")
    ax.set(title="Fig. 4a   Braiding angle", xlabel=r"$\theta$ [rad]", ylabel=r"$\tau\,[2\pi/\Omega]$")
    ax.legend()
    ax = axs[0, 1]
    calc = result("fig4b")
    ax.plot(calc[:, 0], calc[:, 4] / PERIOD, ":", color="0.4", label="Eq. (5)")
    for j, noise in enumerate((0, 1, 5)):
        T, tau, low, high = author(f"fig4b_noise0{noise}").T
        color = COLORS[j]
        if noise == 0:
            ax.plot(T, tau, "x", ms=4, color="0.5", label="0% as deposited")
            T = T * 2 ** 0.2
        ax.errorbar(T, tau, yerr=[tau - low, high - tau], fmt=".", ms=4,
                    color=color, alpha=0.65)
        ax.plot(calc[:, 0], calc[:, j + 1] / PERIOD, color=color,
                label=f"{noise * 10}% half-width")
    ax.set(title="Fig. 4b   QPC1 transmission", xlabel=r"$T_1$", ylabel=r"$\tau\,[2\pi/\Omega]$",
           xscale="log", yscale="log", ylim=(0.2, 15000))
    ax.legend(fontsize=8)
    calc = result("fig4c")
    for k, (ax, title) in enumerate(zip(axs[1], ["Fig. 4c   Inferred current conversion",
                                               "Fig. 4c   Current conversion from paper label"])):
        for j, digit in enumerate((1, 3, 5, 7, 9)):
            x, tau, low, high = author(f"fig4c_0{digit}").T
            color = COLORS[j]
            ax.errorbar(x, tau, yerr=[tau - low, high - tau], fmt=".", ms=3, lw=0.5,
                        color=color, alpha=0.55)
            ax.plot(calc[:, 0] * (2 if k == 0 else PERIOD), calc[:, j + 1] / PERIOD,
                    color=color, lw=1.05, label=f"{digit / 10:.1f}")
        ax.set(title=title, xlabel="Deposited current coordinate",
               ylabel=r"$\tau\,[2\pi/\Omega]$", xlim=(3, 20000), ylim=(1, 5500),
               xscale="log", yscale="log")
    axs[1, 0].legend(title=r"$T_1$", ncol=3, loc="upper right", fontsize=8)
    save(fig, "figure4")


if __name__ == "__main__":
    fig3()
    fig4()

