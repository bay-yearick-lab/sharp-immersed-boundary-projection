"""Build the README figures.

Usage:
    python tools/make_readme_assets.py                 # hero + result cards from data/*.csv
    python tools/make_readme_assets.py --thesis T.pdf  # also re-crop the thesis figures (needs pdftoppm)

Every number is read from data/convergence_tables.csv; nothing is typed in by hand.
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Circle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sharpib.orders import load_tables, order_table  # noqa: E402

OUT = ROOT / "assets"
OUT.mkdir(exist_ok=True)
STYLE = ROOT.parent / "_style" / "lab.mplstyle"
if STYLE.exists():
    plt.style.use(str(STYLE))
INK, TEAL, AMBER, SLATE, CORAL, GRAY = "#1B2A41", "#0F9D8A", "#F2A541", "#3D5A80", "#E07A5F", "#8D99AE"
LIGHT = "#E6E9EF"
T = load_tables()
O = order_table(T)


def trunc(x):
    return np.floor(x * 100 + 1e-9) / 100


# ------------------------------------------------------------------ hero
def hero():
    plt.rcParams["savefig.bbox"] = "standard"
    fig = plt.figure(figsize=(8.0, 2.8), dpi=200)
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([0.02, 0.02, 0.38, 0.96])
    ax.set_xlim(-0.15, 6.15); ax.set_ylim(-1.3, 4.3); ax.set_aspect("equal"); ax.axis("off")
    nx, ny = 6, 4
    # body: circle centred off-grid, grey interior
    cx, cy, R = 0.4, -0.6, 3.55
    body = Circle((cx, cy), R, facecolor="#DDE2EA", edgecolor="none", zorder=0)
    ax.add_patch(body)
    body.set_clip_path(Rectangle((0, 0), nx, ny, transform=ax.transData))
    for i in range(nx + 1):
        ax.plot([i, i], [0, ny], color="#B8C0CE", lw=0.8, zorder=1)
    for j in range(ny + 1):
        ax.plot([0, nx], [j, j], color="#B8C0CE", lw=0.8, zorder=1)
    th = np.linspace(0, np.pi / 2, 400)
    xs, ys = cx + R * np.cos(th), cy + R * np.sin(th)
    m = (xs >= 0) & (xs <= nx) & (ys >= 0) & (ys <= ny)
    ax.plot(xs[m], ys[m], color=INK, lw=2.0, zorder=4)
    # face velocities: u on vertical faces, v on horizontal faces
    for i in range(nx + 1):
        for j in range(ny):
            ax.add_patch(FancyArrowPatch((i - 0.17, j + 0.5), (i + 0.17, j + 0.5), arrowstyle="-|>",
                                         mutation_scale=6, color=TEAL, lw=1.1, zorder=3))
    for i in range(nx):
        for j in range(ny + 1):
            ax.add_patch(FancyArrowPatch((i + 0.5, j - 0.17), (i + 0.5, j + 0.17), arrowstyle="-|>",
                                         mutation_scale=6, color=CORAL, lw=1.1, zorder=3))

    # Lagrangian points: one set per staggered lattice, at the boundary-segment centres
    def lattice_points(offx, offy):
        pts = []
        for i in range(-1, nx + 1):
            for j in range(-1, ny + 1):
                x0, x1, y0, y1 = i + offx, i + 1 + offx, j + offy, j + 1 + offy
                sel = (xs >= x0) & (xs < x1) & (ys >= y0) & (ys < y1) & m
                if sel.sum() > 3:
                    k = np.where(sel)[0]
                    pts.append((xs[k].mean(), ys[k].mean()))
        return np.array(pts)
    pu = lattice_points(0.0, 0.5)   # u lattice: nodes at (i, j+1/2)
    pv = lattice_points(0.5, 0.0)   # v lattice: nodes at (i+1/2, j)
    ax.scatter(pu[:, 0], pu[:, 1], s=16, color=TEAL, edgecolor="white", lw=0.6, zorder=6)
    ax.scatter(pv[:, 0], pv[:, 1], s=16, color=CORAL, edgecolor="white", lw=0.6, zorder=6)
    # highlight one u-lattice bilinear stencil
    k = np.argmin(np.abs(pu[:, 0] - 3.0) + np.abs(pu[:, 1] - 2.0))
    xb, yb = pu[k]
    i0, j0 = np.floor(xb), np.floor(yb - 0.5) + 0.5
    ax.add_patch(Rectangle((i0, j0), 1, 1, facecolor=TEAL, alpha=0.13, edgecolor=TEAL, lw=1.4, zorder=2))
    for (a, b) in [(i0, j0), (i0 + 1, j0), (i0, j0 + 1), (i0 + 1, j0 + 1)]:
        ax.plot([xb, a], [yb, b], color=TEAL, lw=0.9, ls=(0, (2, 1.5)), zorder=5)
        ax.scatter([a], [b], s=26, facecolor="white", edgecolor=TEAL, lw=1.4, zorder=7)
    ax.scatter([xb], [yb], s=42, color=INK, zorder=8)

    tx = fig.add_axes([0.43, 0.0, 0.57, 1.0]); tx.axis("off")
    tx.text(0.0, 0.80, "sharp-immersed-boundary-projection", fontsize=14.5, fontweight="bold", color=INK,
            transform=tx.transAxes)
    tx.text(0.0, 0.66, "Projection method for incompressible Navier-Stokes on a staggered grid;",
            fontsize=7.9, color=SLATE, transform=tx.transAxes)
    tx.text(0.0, 0.585, "the boundary couples through multi-linear interpolation, not a smoothed delta",
            fontsize=7.9, color=SLATE, transform=tx.transAxes)
    ps = [trunc(O[(c, s, "p")]["L2"]) for c, s in
          [("stokes_uniform", "temporal"), ("navier_stokes_uniform", "temporal"), ("stokes_uniform", "spatial")]]
    for y, val, lab in [(0.38, ps[0], "Stokes, temporal"), (0.24, ps[1], "Navier-Stokes, temporal"),
                        (0.10, ps[2], "Stokes, spatial")]:
        tx.text(0.0, y, f"{val:.2f}", fontsize=17, fontweight="bold", color=TEAL, transform=tx.transAxes)
        tx.text(0.15, y + 0.02, f"pressure order (L2), {lab}", fontsize=9, color=INK, transform=tx.transAxes)
    for (x, y, col, lab) in [(0.2, -0.55, TEAL, "u faces, u-lattice points"), (3.25, -0.55, CORAL, "v faces, v-lattice points"),
                             (0.2, -1.0, INK, "boundary point with its 4-node multi-linear stencil")]:
        ax.scatter([x], [y], s=14, color=col, clip_on=False)
        ax.text(x + 0.2, y, lab, fontsize=6.6, color=INK, va="center")
    fig.savefig(OUT / "hero.png", dpi=200, facecolor="white", bbox_inches=None)
    plt.close(fig)
    plt.rcParams["savefig.bbox"] = "tight"


# ------------------------------------------------------------------ card 1: pressure convergence
def card_pressure():
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.7), gridspec_kw=dict(width_ratios=[1.15, 1]))
    for case, col, lab in [("stokes_uniform", TEAL, "Stokes"), ("navier_stokes_uniform", SLATE, "Navier-Stokes")]:
        r = T[(case, "temporal", "p")]
        for norm, mk, ls in [("L2", "o", "-"), ("Linf", "s", "--")]:
            o = trunc(O[(case, "temporal", "p")][norm])
            a.loglog(r["refine"], r[norm], marker=mk, ls=ls, color=col, lw=2, ms=6,
                     label=f"{lab}, {norm.replace('inf', r'$_\infty$')}: {o:.2f}")
    dt = np.array([1e-3, 2.5e-4])
    e0 = 4e-5
    a.loglog(dt, e0 * (dt / dt[0]) ** 1, color=AMBER, lw=2, ls=":", label="slope 1, typical fractional-step pressure")
    a.loglog(dt, 4e-8 * (dt / dt[-1]) ** 2, color=GRAY, lw=1.2, ls="-.", label="slope 2")
    a.set_xticks([2.5e-4, 5e-4, 1e-3]); a.set_xticklabels(["2.5e-4", "5e-4", "1e-3"]); a.minorticks_off()
    a.set_ylim(2e-8, 8e-3)
    a.set_xlabel(r"time step $\Delta t$"); a.set_ylabel("pressure error")
    a.set_title(r"Temporal, $32^3$, $T = 0.1$", fontsize=12)
    a.legend(fontsize=7, loc="upper left", ncol=1)
    r = T[("stokes_uniform", "spatial", "p")]
    h = 1.0 / r["refine"]
    for norm, mk, ls, col in [("L1", "^", "-", TEAL), ("L2", "o", "-", SLATE), ("Linf", "s", "--", INK)]:
        o = trunc(O[("stokes_uniform", "spatial", "p")][norm])
        b.loglog(h, r[norm], marker=mk, ls=ls, color=col, lw=2, ms=6, label=f"{norm.replace('inf', r'$_\infty$')}: {o:.2f}")
    b.loglog(h, 3e-1 * (h / h[0]) ** 1, color=AMBER, lw=2, ls=":", label="slope 1")
    b.set_xticks(h); b.set_xticklabels([f"1/{int(n)}" for n in r["refine"]]); b.minorticks_off()
    b.set_xlabel("grid spacing h"); b.set_title(r"Spatial (manufactured solution), $\Delta t = 10^{-3}$", fontsize=12)
    b.legend(fontsize=8, loc="lower right")
    fig.suptitle("Pressure converges at second order in time and space", fontweight="bold", color=INK, fontsize=14)
    fig.tight_layout(); fig.savefig(OUT / "card_pressure_convergence.png", dpi=200); plt.close(fig)


# ------------------------------------------------------------------ card 2: order table
def card_orders():
    groups = [("stokes_uniform", "temporal", "Stokes\ntemporal, uniform"), ("stokes_uniform", "spatial", "Stokes\nspatial, uniform"),
              ("navier_stokes_uniform", "temporal", "Navier-Stokes\ntemporal, uniform"),
              ("navier_stokes_stretched", "temporal", "Navier-Stokes\ntemporal, stretched")]
    norms = ["L1", "L2", "Linf"]
    fig, axes = plt.subplots(1, 4, figsize=(8, 3.2), sharey=True)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("ord", [AMBER, "#F7F3E8", TEAL])
    norm = matplotlib.colors.TwoSlopeNorm(vmin=1.0, vcenter=1.5, vmax=2.05)
    for ax, (case, study, title) in zip(axes, groups):
        M = np.array([[O[(case, study, v)][n] for n in norms] for v in "uvwp"])
        ax.imshow(M, cmap=cmap, norm=norm, aspect="auto")
        for i in range(4):
            for j in range(3):
                ax.text(j, i, f"{trunc(M[i, j]):.2f}", ha="center", va="center", fontsize=10,
                        color="white" if M[i, j] > 1.9 else INK, fontweight="bold" if i == 3 else "normal")
        ax.set_xticks(range(3)); ax.set_xticklabels(["L1", "L2", r"L$_\infty$"])
        ax.set_yticks(range(4)); ax.set_yticklabels(["u", "v", "w", "p"])
        ax.set_title(title, fontsize=9.5)
        ax.grid(False)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
        ax.axhline(2.5, color="white", lw=2.5)
    fig.suptitle("Measured order of accuracy, triply periodic manufactured solutions",
                 fontweight="bold", color=INK, fontsize=13)
    fig.tight_layout(); fig.savefig(OUT / "card_order_table.png", dpi=200); plt.close(fig)


# ------------------------------------------------------------------ thesis figure crops
def thesis_crops(pdf):
    from PIL import Image
    with tempfile.TemporaryDirectory() as d:
        for page, box, name in [(83, (330, 180, 1330, 1350), "thesis_lagrangian_points.png"),
                                (82, (540, 1110, 1150, 1560), "thesis_bilinear_stencil.png")]:
            subprocess.run(["pdftoppm", "-f", str(page), "-l", str(page), "-r", "200", "-png", str(pdf),
                            f"{d}/p"], check=True)
            img = Image.open(next(Path(d).glob(f"p-*{page}.png")))
            img.crop(box).save(OUT / name, optimize=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--thesis", type=Path, default=None)
    args = ap.parse_args()
    hero(); card_pressure(); card_orders()
    if args.thesis:
        thesis_crops(args.thesis)
