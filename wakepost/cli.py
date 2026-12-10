"""Command line:  python -m wakepost gdfidl ROOT [options]   (or: wakepost gdfidl ...)"""
from __future__ import annotations
import argparse
import os
import sys

from . import factors


def _gdfidl(a):
    from . import gdfidl
    if not os.path.isdir(a.root):
        print(f"error: {a.root} is not a folder", file=sys.stderr)
        return 1
    geoms = a.geometries or gdfidl.find_geometries(a.root)
    if not geoms:
        print(f"error: no geometry folders with '{gdfidl.FOLDERS['z']}' under {a.root}", file=sys.stderr)
        return 1
    walls = a.walls or gdfidl.default_walls(a.root, geoms)
    ref = a.reference or ("baseline" if "baseline" in geoms else geoms[0])

    def flag(g, yes, no):
        return True if g in yes else (False if g in no else None)
    asym = {g: (flag(g, a.asym_x, a.sym_x), flag(g, a.asym_y, a.sym_y)) for g in geoms}

    print(f"root: {a.root}\ngeometries: {', '.join(geoms)}\nwalls: {', '.join(walls)}"
          f"\nreference: {ref}\n")
    try:
        cond = gdfidl.run_conditions(a.root, geoms, walls)
    except (OSError, AttributeError) as e:
        print(f"error reading run.gdf: {e}", file=sys.stderr)
        return 1
    print("run conditions read from run.gdf:")
    for c in cond:
        print(f"  {c['geometry']:>14} {c['folder']:<10} sigma={c['sigma_mm']:.3g} mm  "
              f"src=({c['x0_mm']:.3g},{c['y0_mm']:.3g}) mm  cxlow={c['cxlow']} cylow={c['cylow']}  "
              f"halve(Dx,Dy)=({c['halve_Dx']},{c['halve_Dy']})  kappa={c['kappa']}  "
              f"box_sym(x,y)=({c['box_sym_x']},{c['box_sym_y']})")
    print()
    if a.check:
        return 0

    try:
        rows, wakes = gdfidl.compare(a.root, geoms, walls, ref, asym)
    except (ValueError, FileNotFoundError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    factors.print_table(rows, ref)
    os.makedirs(a.outdir, exist_ok=True)
    p = os.path.join(a.outdir, "loss_kick_factors.csv")
    factors.write_csv(p, rows)
    print("\nwrote", p)
    if not a.no_wake_csv:
        for (g, w), r in wakes.items():
            p = os.path.join(a.outdir, f"wake_{g}_{w}.csv")
            factors.write_wake_csv(p, r)
            print("wrote", p)
    if a.plot:
        for p in factors.plot_wakes(wakes, geoms, walls, a.outdir):
            print("wrote", p)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="wakepost",
                                 description="Loss / kick factors from EM-solver wake potentials")
    sub = ap.add_subparsers(dest="code", required=True, metavar="CODE")

    g = sub.add_parser("gdfidl", help="GdfidL runs: ROOT/<geometry>/{x0y0,x0.5y0,x0y0.5}[_Cu]/")
    g.add_argument("root", help="folder holding one sub-folder per geometry")
    g.add_argument("-g", "--geometries", nargs="+",
                   help="geometries to compare (default: every sub-folder with x0y0)")
    g.add_argument("-w", "--walls", nargs="+", choices=["PEC", "Cu"],
                   help="wall cases (default: PEC, plus Cu if the _Cu folders exist)")
    g.add_argument("-r", "--reference",
                   help="geometry for the %% change (default: 'baseline' if present, else the first)")
    g.add_argument("-o", "--outdir", default=".", help="where CSV / PNG files go (default: .)")
    g.add_argument("--asym-x", nargs="*", default=[], metavar="GEOM",
                   help="force: asymmetric in x (subtract the on-axis reference wake)")
    g.add_argument("--asym-y", nargs="*", default=[], metavar="GEOM", help="force: asymmetric in y")
    g.add_argument("--sym-x", nargs="*", default=[], metavar="GEOM", help="force: symmetric in x")
    g.add_argument("--sym-y", nargs="*", default=[], metavar="GEOM", help="force: symmetric in y")
    g.add_argument("--check", action="store_true",
                   help="only print what was read from each run.gdf, then stop")
    g.add_argument("--plot", action="store_true", help="also save wakes_<wall>.png")
    g.add_argument("--no-wake-csv", action="store_true", help="do not write wake_<geom>_<wall>.csv")
    g.set_defaults(func=_gdfidl)

    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    raise SystemExit(main())
