"""Vector plots. The PNG copy of the geometric comparison is for GitHub."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpmath import mp
import cycloid as cy

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
navy, teal, orange, gray = "#15324A", "#00776C", "#B94618", "#4F6475"
plt.rcParams.update({"font.size": 9, "text.color": navy, "axes.labelcolor": gray,
                     "xtick.color": gray, "ytick.color": gray, "axes.edgecolor": "#BCCAD0",
                     "axes.spines.right": False, "axes.spines.top": False,
                     "axes.titleweight": "bold", "axes.titlelocation": "left",
                     "axes.titlecolor": navy, "pdf.fonttype": 42, "axes.linewidth": .7,
                     "xtick.major.width": .6, "ytick.major.width": .6,
                     "axes.titlesize": 10, "axes.titlepad": 9})


def save(fig, name):
    fig.savefig(OUT/(name+".pdf"), metadata={"CreationDate": None, "ModDate": None})
    if name == "geometry":
        fig.savefig(OUT/(name+".png"), dpi=220)
    plt.close(fig)


def records(file):
    with (ROOT/"data"/(file+".csv")).open() as stream:
        return list(csv.DictReader(stream))


def geometry():
    mp.dps = 50
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.42))
    fig.subplots_adjust(left=.07, bottom=.13, right=.975, top=.85, wspace=.22)
    theta = np.linspace(0, np.pi, 501)
    for ax, mesh, label, color in zip(axes, [cy.equal_x, cy.angular],
                                       ["A   Equal horizontal steps", "B   Equal angle steps"],
                                       [orange, teal]):
        t = np.array(mesh(mp.zero, mp.pi, 6), dtype=float)
        x, y = t-np.sin(t), 1-np.cos(t)
        ax.set_aspect("equal")
        ax.set_title(label, color=color)
        ax.set_xlim(-.10, 3.26)
        ax.set_ylim(2.13, -.10)
        ax.set_xticks([0, 1, 2, np.pi], ["0", "1", "2", r"$\pi$"])
        ax.set_yticks([0, 1, 2])
        ax.plot(theta-np.sin(theta), 1-np.cos(theta), color=navy, lw=1.1)
        ax.plot(x, y, "o-", color=color, lw=1.5, ms=4.9, mec="white", mew=.6)
        ax.annotate("first joint", xy=(x[1], y[1]), xytext=(1.05, .45),
                    arrowprops={"arrowstyle": "->", "color": gray, "lw": .8},
                    fontsize=8.5, color=gray)
        ax.text(3.18, 1.22, "delay  %.5f" % float(cy.excess(mesh(mp.zero, mp.pi, 6))),
                color=color, ha="right", size=8.8, weight="bold")
    save(fig, "geometry")


def results():
    rows = records("comparison")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.4, 2.94))
    fig.subplots_adjust(left=.10, right=.979, bottom=.185, top=.86, wspace=.40)
    ns = [8, 16, 32, 64, 128, 256, 512]
    ticks = ns[::2]
    for p in (ax, bx):
        p.set_xscale("log", base=2)
        p.set_xticks(ticks, labels=list(map(str, ticks)))
        p.grid(axis="y", color="#D9E2E5", linewidth=.55)
        p.set_xlabel("Number of chords")
        p.set_axisbelow(True)
    ax.set_title("A   Delay from rest")
    bx.set_title("B   First optimal angle step")
    ax.set_yscale("log")
    ax.set_yticks([1e-2, 1e-4, 1e-6])
    ax.set_ylim(5e-7, 1.1e-1)
    for mesh, color, marker in [("horizontal", orange, "s"), ("optimal", teal, "o")]:
        s = [float(r["E"]) for r in rows if r["mesh"] == mesh and r["case"] == "rest"]
        ax.plot(ns, s, marker+"-", color=color, lw=1.6, ms=4)
    ax.text(37, .015, "equal x", color=orange, weight="bold", size=8.5)
    ax.text(11, 1.7e-5, "optimal", color=teal, weight="bold", size=8.5)
    for case, color, marker in [("rest", teal, "o"), ("moving", navy, "D")]:
        s = [float(r["first"]) for r in rows if r["mesh"] == "optimal" and r["case"] == case]
        bx.plot(ns, s, marker+"-", color=color, ms=4, lw=1.5)
    bx.set_ylim(.853, 1.02)
    bx.set_yticks([.88, .92, .96, 1])
    bx.axhline(.8774702, lw=1, color=teal, ls=(0, (3, 3)))
    bx.text(15, .974, "moving start", color=navy, weight="bold", size=8.5)
    bx.text(15, .905, "from rest", color=teal, weight="bold", size=8.5)
    bx.set_ylabel(r"$h_1/H$", labelpad=2)
    save(fig, "rates")


def correction():
    rows = records("comparison")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.4, 2.62))
    fig.subplots_adjust(left=.096, right=.975, bottom=.205, top=.855, wspace=.34)
    ax.set_title("A   Optimal spacing near release")
    bx.set_title("B   Third-order correction")
    mesh = np.array([float(r["gap_ratio"]) for r in records("mesh128")])
    ax.set_xticks([1, 3, 6, 9, 12])
    ax.axhline(1, ls="--", lw=1, color=gray)
    ax.plot(range(1, 13), mesh[:12], "o-", color=teal, lw=1.4, ms=4)
    ax.set_ylabel(r"$h_j/H$", labelpad=1)
    ax.set_ylim(.865, 1.02)
    ax.set_xlabel("Chord number")
    for rule, color, marker, limit in [("angular", navy, "D", np.pi**2/2304),
                                       ("optimal", teal, "o", .003679747911117)]:
        r = [i for i in rows if i["case"] == "rest" and i["mesh"] == rule]
        bx.plot([float(i["n"]) for i in r], [1000*float(i["K_est"]) for i in r],
                marker+"-", color=color, ms=4, lw=1.4)
        bx.axhline(limit*1000, color=color, ls="--", lw=.8)
    bx.set_xscale("log", base=2)
    bx.set_ylim(3.58, 4.7)
    bx.set_xticks([8, 32, 128, 512], labels=["8", "32", "128", "512"])
    bx.text(32, 4.45, "equal angle", color=navy, weight="bold", size=8.5)
    bx.text(32, 3.9, "optimal", color=teal, weight="bold", size=8.5)
    bx.set_xlabel("Number of chords")
    for p in (ax, bx):
        p.grid(axis="y", color="#D9E2E5", linewidth=.55)
        p.set_axisbelow(True)
    save(fig, "boundary")


if __name__ == "__main__":
    geometry()
    results()
    correction()
