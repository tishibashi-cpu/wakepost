"""Command line:  wakepost {gdfidl,echo3d,cst,iw2d} ...   (or: python -m wakepost ...)"""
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
    if a.pseudo_green:
        for (g, w), r in wakes.items():
            d = factors.write_pseudo_green(os.path.join(a.outdir, "pseudo_green", f"{g}_{w}"), r)
            print(f"wrote {d}/  (sigma_z = {r['z']['sigma'] * 1e3:.3g} mm, as simulated)")
    if a.plot:
        for p in factors.plot_wakes(wakes, geoms, walls, a.outdir):
            print("wrote", p)
    return 0


def _expand_cases(paths, is_case):
    """Each path is a case folder, or a folder holding case folders."""
    out = []
    for p in paths:
        p = os.path.normpath(p)
        if is_case(p):
            out.append(p)
        elif os.path.isdir(p):
            subs = sorted(os.path.join(p, d) for d in os.listdir(p)
                          if os.path.isdir(os.path.join(p, d)) and is_case(os.path.join(p, d)))
            if not subs:
                raise FileNotFoundError(f"{p}: not a case folder and holds no case folders")
            out.extend(subs)
        else:
            raise FileNotFoundError(f"{p}: no such folder")
    return out


def _simple(a):
    """echo3d / cst / iw2d: one folder per case, no wall split."""
    from importlib import import_module
    mod = import_module(f".{a.code}", __package__)
    if a.sigma is not None and a.sigma <= 0:
        print("error: --sigma must be positive (in metres, e.g. 0.5e-3)", file=sys.stderr)
        return 1
    if a.sigma is None and a.code != "echo3d":
        print("error: --sigma is required", file=sys.stderr)
        return 1
    try:
        cases = _expand_cases(a.cases, mod.is_case)
    except FileNotFoundError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    names = [os.path.basename(c) for c in cases]
    if len(set(names)) != len(names):
        print("error: two cases have the same folder name", file=sys.stderr)
        return 1
    ref = a.reference or names[0]
    if ref not in names:
        print(f"error: reference {ref} is not among the cases {names}", file=sys.stderr)
        return 1
    kind = "convolved to" if a.code == "iw2d" else "simulated with"
    sig_txt = (f"{a.sigma * 1e3:.4g} mm ({kind})" if a.sigma is not None
               else "from the input files")
    print(f"code: {a.code}\ncases: {', '.join(names)}\nreference: {ref}\nsigma_z: {sig_txt}\n")
    results = {}
    try:
        for c, n in zip(cases, names):
            if a.code == "iw2d":
                results[n] = mod.analyse_case(c, a.sigma, a.length, a.element_length)
                r = results[n]["z"]
                lim = r["impedance_length"]
                lim_txt = f"{lim:g} m" if lim is not None else "not found"
                print(f"{n}: impedance length in the IW2D input = {lim_txt}; "
                      f"factor on the wakes = {r['length_factor']:g}"
                      + (f" (element length {a.element_length:g} m)" if a.element_length else ""))
            elif a.code == "echo3d":
                if mod._runs_in(c):
                    print(f"{n}: runs read from input.txt")
                    print("\n".join(mod.describe(c, a.axis_run)))
                results[n] = mod.analyse_case(c, a.sigma, a.axis_run)
                print(f"{n}: sigma_z = {results[n]['z']['sigma'] * 1e3:.4g} mm\n")
            else:
                results[n] = mod.analyse_case(c, a.sigma)
    except (ValueError, FileNotFoundError, OSError, KeyError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    if a.check:
        return 0
    rows = factors.summarise(results, ref)
    factors.print_table(rows, ref)
    if any(k.endswith("_code") for r in rows for k in r):
        print("(k_*_code in the CSV: factors written by the solver itself)")
    os.makedirs(a.outdir, exist_ok=True)
    p = os.path.join(a.outdir, "loss_kick_factors.csv")
    factors.write_csv(p, rows)
    print("\nwrote", p)
    if not a.no_wake_csv:
        for n, r in results.items():
            p = os.path.join(a.outdir, f"wake_{n}.csv")
            factors.write_wake_csv(p, r)
            print("wrote", p)
    if a.pseudo_green:
        for n, r in results.items():
            d = factors.write_pseudo_green(os.path.join(a.outdir, "pseudo_green", n), r)
            print("wrote", d + "/")
    if a.plot:
        wakes = {(n, None): r for n, r in results.items()}
        for p in factors.plot_wakes(wakes, names, [None], a.outdir):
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
    g.add_argument("--pseudo-green", action="store_true",
                   help="also write pseudo_green/<geom>_<wall>/{z,Dx,Dy,Qx,Qy}.txt "
                        "(time [ns], W) at the simulated sigma_z, for tracking codes")
    g.set_defaults(func=_gdfidl)

    helps = {
        "echo3d": ("ECHO3D: CASE/<run>/Results/{input.txt,wake3Dindirect.bin}, or CASE/wake/wake*.txt",
                   "sigma_z [m]; read from input.txt when present (then only checked)"),
        "cst": ("CST runs: CASE/wake{z,Dx,Dy,Qx,Qy}.txt",
                "sigma_z used in the CST runs [m] (required; not in the files)"),
        "iw2d": ("IW2D Green functions: CASE/W{long,xdip,ydip,xquad,yquad}W*_precise.dat",
                 "sigma_z of the Gaussian bunch to convolve with [m] (required), e.g. 0.5e-3"),
    }
    for code, (h, sh) in helps.items():
        p = sub.add_parser(code, help=h)
        p.add_argument("cases", nargs="+", help="case folders, or folders holding case folders")
        p.add_argument("-s", "--sigma", type=float, required=(code != "echo3d"), help=sh)
        p.add_argument("-r", "--reference", help="case for the %% change (default: the first)")
        p.add_argument("-o", "--outdir", default=".", help="where CSV / PNG files go (default: .)")
        p.add_argument("--plot", action="store_true", help="also save wakes.png")
        p.add_argument("--no-wake-csv", action="store_true", help="do not write wake_<case>.csv")
        p.add_argument("--pseudo-green", action="store_true",
                       help="also write pseudo_green/<case>/{z,Dx,Dy,Qx,Qy}.txt (time [ns], W) "
                            "for tracking codes" + (" (convolved to --sigma)" if code == "iw2d"
                                                    else " (at the simulated sigma_z)"))
        if code == "echo3d":
            p.add_argument("--axis-run", metavar="RUN",
                           help="run folder used for the longitudinal / quadrupolar wakes in a full "
                                "model (default: the run whose beam is closest to y = z = 0)")
            p.add_argument("--check", action="store_true",
                           help="only show how each run is used, then stop")
        else:
            p.set_defaults(check=False)
        if code == "iw2d":
            g2 = p.add_mutually_exclusive_group()
            g2.add_argument("--element-length", type=float, metavar="L",
                            help="real length of the element [m]; the wakes are scaled by "
                                 "L / (Impedance Length in the IW2D input file)")
            g2.add_argument("--length", type=float, default=None,
                            help="plain factor on the wakes, for cases without an input file "
                                 "(default 1)")
        p.set_defaults(func=_simple, code=code)

    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    raise SystemExit(main())
