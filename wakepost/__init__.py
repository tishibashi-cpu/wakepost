"""wakepost - post-processing of wake potentials from EM solvers.

Code-independent parts (bunch weighting, Green-function convolution,
loss / kick factors, comparison tables, pseudo-Green output) are in
wakepost.factors; each solver has its own reader module:
wakepost.gdfidl, wakepost.echo3d, wakepost.cst, wakepost.iw2d.
"""
__version__ = "0.3.1"
