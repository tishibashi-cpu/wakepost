"""CST Wakefield Solver reader for wakepost.

Expected layout:  CASE/wake{z,Dx,Dy,Qx,Qy}.txt   (letter case ignored)
  3 header lines, e.g.
    #Parameters = {xp=0.5; xs=0; yp=0; ys=0; Mesh Pass=1}
    #"s / mm"   "X (1) [Real Part]"
  column 1: s [mm]; column 2: W [V/pC] at the offsets of the header.

The offset used for normalisation is read from the header (mm): for x
components the non-zero one of xp / xs, for y components of yp / ys. In the
example data, wakeD* have the beam (xp / yp) offset and wakeQ* the
integration path (xs / ys) offset, and the results show k_Qx = -k_Qy.
Sign: as written (as in the original cst_process notebook). No factor 1/2.
CST computes a wake potential for its own bunch: sigma_z must be the run's.
"""
from __future__ import annotations
import os
import re

import numpy as np

from .factors import KINDS, fill_nan, make_result


def _find(case, kind):
    want = f"wake{kind}.txt".lower()
    for f in os.listdir(case):
        if f.lower() == want:
            return os.path.join(case, f)
    raise FileNotFoundError(f"{case}: no wake{kind}.txt")


def is_case(path):
    try:
        _find(path, "z")
        return True
    except (FileNotFoundError, NotADirectoryError):
        return False


def read_header(path):
    """{'xp': mm, 'xs': mm, 'yp': mm, 'ys': mm} from the '#Parameters' line."""
    first = open(path, errors="replace").readline()
    return {k: float(v) for k, v in re.findall(r"\b([xy][ps])\s*=\s*([-+\d.eE]+)", first)}


def read_wake(case, kind):
    p = _find(case, kind)
    d = np.loadtxt(p, comments="#", ndmin=2)
    return d[:, 0] * 1e-3, fill_nan(d[:, 1]), read_header(p)     # mm -> m


def offset(header, kind):
    """Offset [m] for a transverse component, from the header."""
    plane = kind[-1].lower()
    vals = [header.get(plane + "p", 0.0), header.get(plane + "s", 0.0)]
    nz = [v for v in vals if v != 0.0]
    if len(nz) != 1:
        raise ValueError(f"wake{kind}: expected exactly one non-zero {plane}p / {plane}s "
                         f"in the header, got {header}")
    return nz[0] * 1e-3


def analyse_case(case, sigma):
    """All five components of one CST case; sigma = the run's sigma_z [m]."""
    out = {}
    for k in KINDS:
        s, w, hdr = read_wake(case, k)
        off = 1.0 if k == "z" else offset(hdr, k)
        out[k] = make_result(s, w / off, sigma, offset=off, header=hdr)
    return out
