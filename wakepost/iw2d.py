"""ImpedanceWake2D (IW2D) reader for wakepost.

Expected layout:  CASE/W{long,xdip,ydip,xquad,yquad}W<name>_precise.dat
  (falls back to the files without _precise, then to CASE/data/wake{z,Dx,...}.txt)
  1 header line; column 1: s [m]; column 2: Green function [V/C] (long) or
  [V/(C m)] (transverse), for the impedance length given to IW2D (normally 1 m).

IW2D gives the wake of a point charge (Green function). It is convolved with
a Gaussian bunch of the chosen sigma_z to give a pseudo-Green function (the
wake potential used as input for tracking codes) and the loss / kick factors.

Length: IW2D gives the wake for the "Impedance Length in m" of its input file
(InputData*.dat in the case folder). With element_length, the wakes are
scaled by element_length / Impedance Length, read from that file; length is a
plain factor for cases without an input file. Give one or the other.

Sign: all components x (-1), as in the original iw2_process notebook, so that
k = -sum(lambda W ds) follows the group's convention. The notebook's extra
flip of the horizontal quadrupolar term (Qx_rev = -1) is NOT applied: IW2D's
own W_xquad = -W_xdip then gives k_Qx = -k_Qy, as for the other codes.
"""
from __future__ import annotations
import glob
import os

import numpy as np

from .factors import KINDS, convolve_green, fill_nan, make_result

IW2D_NAMES = {"z": "Wlong", "Dx": "Wxdip", "Dy": "Wydip", "Qx": "Wxquad", "Qy": "Wyquad"}
SIGN = {k: -1.0 for k in KINDS}


def find_file(case, kind):
    pre = IW2D_NAMES[kind]
    for pat in (f"{pre}W*_precise.dat", f"{pre}W*.dat"):
        hits = sorted(f for f in glob.glob(os.path.join(case, pat))
                      if pat.endswith("_precise.dat") or not f.endswith("_precise.dat"))
        if len(hits) > 1:
            raise ValueError(f"{case}: several {pat} files: {[os.path.basename(h) for h in hits]}")
        if hits:
            return hits[0]
    p = os.path.join(case, "data", f"wake{kind}.txt")
    if os.path.isfile(p):
        return p
    raise FileNotFoundError(f"{case}: no {pre}W*.dat or data/wake{kind}.txt")


def impedance_length(case):
    """'Impedance Length in m' from the IW2D input file in the case folder, or None."""
    files = sorted(glob.glob(os.path.join(case, "InputData*.dat")))
    if len(files) > 1:
        raise ValueError(f"{case}: several InputData*.dat files: "
                         f"{[os.path.basename(f) for f in files]}")
    if not files:
        return None
    for line in open(files[0], errors="replace"):
        if line.lower().startswith("impedance length in m"):
            try:
                return float(line.split(":", 1)[1].split()[0])
            except (IndexError, ValueError):
                raise ValueError(f"{files[0]}: cannot read the impedance length from {line.strip()!r}")
    return None


def length_factor(case, length=None, element_length=None):
    """(factor, impedance_length) for the wakes of one case."""
    lim = impedance_length(case)
    if element_length is not None:
        if length not in (None, 1.0):
            raise ValueError("give --length or --element-length, not both")
        if lim is None:
            raise ValueError(f"{case}: no InputData*.dat with 'Impedance Length in m'; "
                             "use --length (a plain factor) instead")
        if lim <= 0:
            raise ValueError(f"{case}: impedance length {lim} in the input file")
        return element_length / lim, lim
    return (1.0 if length is None else length), lim


def is_case(path):
    try:
        find_file(path, "z")
        return True
    except (FileNotFoundError, ValueError):
        return False


def read_green(case, kind):
    p = find_file(case, kind)
    d = np.genfromtxt(p, skip_header=1)
    return d[:, 0], fill_nan(d[:, 1]) * 1e-12, p      # V/C -> V/pC


def analyse_case(case, sigma, length=None, element_length=None):
    """All five components of one IW2D case, convolved to sigma_z = sigma [m].
    element_length [m]: real length of the element; the wakes are scaled by
    element_length / (Impedance Length of the IW2D input file).
    length: plain factor on the wakes instead (default 1)."""
    factor, lim = length_factor(case, length, element_length)
    out = {}
    for k in KINDS:
        s, g, p = read_green(case, k)
        s2, w = convolve_green(s, SIGN[k] * factor * g, sigma)
        out[k] = make_result(s2, w, sigma, sigma_sim=0.0, source=os.path.basename(p),
                             length_factor=factor, impedance_length=lim,
                             element_length=element_length)
    return out
