"""wakepost - post-processing of wake potentials from EM solvers.

Code-independent parts (bunch weighting, loss / kick factors, comparison
tables) are in wakepost.factors; each solver has its own reader module
(wakepost.gdfidl so far).
"""
__version__ = "0.1.0"
