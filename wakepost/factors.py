"""Code-independent part of wakepost.

Conventions (same as the group's original notebook):
  s > 0 behind the bunch; wakes as V/As from the solver -> x 1e-12 -> V/pC
  loss factor  k_l = -sum(lambda * W_l) ds                 [V/pC]
  kick factor  k_t = -sum(lambda * W_t) ds / offset (x f)  [V/pC/m]
"""
from __future__ import annotations
import csv
import os
from dataclasses import dataclass

import numpy as np

KINDS = ["z", "Qx", "Qy", "Dx", "Dy"]          # longitudinal, quadrupolar x/y, dipolar x/y
UNITS = {"z": "V/pC", "Qx": "V/pC/m", "Qy": "V/pC/m", "Dx": "V/pC/m", "Dy": "V/pC/m"}


@dataclass
class Curve:
    """One wake potential as written by a solver."""
    s: np.ndarray                 # [m]
    w: np.ndarray                 # [V/As]
    xy: tuple = (0.0, 0.0)        # witness position (x, y) [m]
    comment: str = ""             # solver's own header text
    charge: tuple | None = None   # (s, rho) of the line charge, if the file has it


def gauss(s, sigma):
    """Normalised Gaussian line density [1/m]."""
    return np.exp(-s**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))


def lengthen(s, w, sigma_sim, sigma_new):
    """Wake potential of a longer Gaussian bunch: convolve with a Gaussian of
    width sqrt(sigma_new^2 - sigma_sim^2) (exact for Gaussian bunches)."""
    if sigma_new is None or np.isclose(sigma_new, sigma_sim):
        return w
    if sigma_new < sigma_sim:
        raise ValueError("cannot shorten the bunch below the simulated sigma")
    ds = s[1] - s[0]
    sg = np.sqrt(sigma_new**2 - sigma_sim**2)
    k = np.arange(-int(6 * sg / ds), int(6 * sg / ds) + 1) * ds
    return np.convolve(w, gauss(k, sg) * ds, mode="same")


def integrate(s, w, sigma):
    """-sum(lambda * W) ds with a Gaussian lambda of rms length sigma."""
    ds = s[1] - s[0]
    return -np.sum(gauss(s, sigma) * w) * ds


def subtract_reference(cur: Curve, ref: Curve) -> Curve:
    """cur - ref on cur's s grid (ref interpolated if the grids differ)."""
    if len(ref.s) == len(cur.s) and np.allclose(ref.s, cur.s):
        rw = ref.w
    else:
        rw = np.interp(cur.s, ref.s, ref.w, left=0.0, right=0.0)
    return Curve(cur.s, cur.w - rw, cur.xy, cur.comment, cur.charge)


def wake_and_factor(cur: Curve, sigma_sim, offset=1.0, mirror=1.0, sigma_eval=None):
    """Scale a solver wake to V/pC (or V/pC/m with offset) and integrate it.
    offset: witness offset (quadrupolar) or source offset (dipolar) [m];
    mirror: 0.5 where an image charge doubled the dipolar wake."""
    sig = sigma_eval or sigma_sim
    w = lengthen(cur.s, cur.w, sigma_sim, sig) * 1e-12 * mirror / offset
    return dict(s=cur.s, w=w, factor=integrate(cur.s, w, sig), sigma=sig,
                sigma_sim=sigma_sim, mirror=mirror, offset=offset, witness=cur.xy)


# --- comparison tables and output ------------------------------------------

def add_percent(rows, reference):
    """Add k_<kind>_vs_<reference>_% to each row (same wall as the reference)."""
    base = {r["wall"]: r for r in rows if r["geometry"] == reference}
    for r in rows:
        b = base.get(r["wall"])
        for k in KINDS:
            r[f"k_{k}_vs_{reference}_%"] = (100 * (r[f"k_{k}"] / b[f"k_{k}"] - 1)
                                            if b else float("nan"))
    return rows


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def write_wake_csv(path, result):
    """result: {kind: wake_and_factor(...)} for one geometry and wall."""
    s = result[KINDS[0]]["s"]
    cols = {"s_m": s}
    for k in KINDS:
        cols[f"W{k}_{UNITS[k].replace('/', '_per_')}"] = np.interp(s, result[k]["s"], result[k]["w"])
    np.savetxt(path, np.column_stack(list(cols.values())), delimiter=",",
               header=",".join(cols), comments="", fmt="%.6e")


def print_table(rows, reference=None):
    head = ["geometry", "wall"] + [f"k_{k}" for k in KINDS]
    print("  ".join(f"{h:>14}" for h in head))
    for r in rows:
        cells = [f"{r['geometry']:>14}", f"{r['wall']:>14}"]
        for k in KINDS:
            v = f"{r[f'k_{k}']:.4g}"
            p = r.get(f"k_{k}_vs_{reference}_%") if reference else None
            if p is not None and r["geometry"] != reference and p == p:
                v += f" ({p:+.1f}%)"
            cells.append(f"{v:>14}")
        print("  ".join(cells))
    print("units: k_z V/pC, others V/pC/m;  k = -sum(lambda W ds)")


def plot_wakes(wakes, geometries, walls, outdir):
    """wakes[(geometry, wall)] = {kind: wake_and_factor(...)}; one PNG per wall."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    label = {"z": "W_z [V/pC]", "Qx": "W_x,Q [V/pC/m]", "Qy": "W_y,Q [V/pC/m]",
             "Dx": "W_x,D [V/pC/m]", "Dy": "W_y,D [V/pC/m]"}
    paths = []
    for w in walls:
        fig, axs = plt.subplots(len(KINDS), 1, figsize=(8, 2.2 * len(KINDS)), sharex=True)
        for ax, k in zip(axs, KINDS):
            for g in geometries:
                r = wakes[(g, w)][k]
                ax.plot(r["s"] * 1e3, r["w"], label=f"{g}: k = {r['factor']:.3g}")
            s = r["s"]
            ymax = np.abs(ax.get_ylim()).max()
            ax.plot(s * 1e3, gauss(s, r["sigma"]) / gauss(0, r["sigma"]) * 0.5 * ymax, ":",
                    c="grey", label="bunch (scaled)")
            ax.axhline(0, c="lightgrey", lw=0.6)
            ax.set_ylabel(label[k])
            ax.legend(fontsize=8, frameon=False)
        axs[-1].set_xlabel("s [mm]")
        axs[0].set_title(f"{w}, sigma_z = {r['sigma'] * 1e3:.2f} mm")
        fig.tight_layout()
        p = os.path.join(outdir, f"wakes_{w}.png")
        fig.savefig(p, dpi=200)
        plt.close(fig)
        paths.append(p)
    return paths
