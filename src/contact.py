"""How much of the roller row can carry load at once.

gap(s; th) = T(s; th) + w(th) - H(s) >= 0
    T : worm mid-surface seen by the wheel tooth      (kinematics, not adjustable)
    H : wheel flank                                    (free design choice)
    w : relief of the worm flank along its own length  (free design choice)
The ratio stays exact because min_s gap = 0 for every wheel angle.
"""
import numpy as np
from geometry import height, normal_factor


def family(p, half, R=0.0, ns=241, nth=41):
    s = np.linspace(-half, half, ns)
    th = np.linspace(p.lo, p.wrap, nth)
    T = height(p, R, s[None], th[:, None]) * normal_factor(p, th)[:, None]
    return s, th, T


def gaps(T, H):
    g = T - H
    return g - g.min(axis=1, keepdims=True)


def loaded_width(s, g, delta):
    """Length of path with gap < delta, for each wheel angle."""
    return (g < delta).sum(1) * (s[1] - s[0])


def simple_envelope(T):
    """Wheel flank cut by a hob that copies the worm: H = min over all wheel angles."""
    return T.min(axis=0)


def elastic_approach(Dw, L, p0, E=206e3, nu=0.3):
    """Approach of the two raceways and roller load at Hertz pressure p0 (steel, N and mm).
    Palmgren: 3.84e-5 Q^0.9 / L^0.8 for ONE contact; a roller has two, hence the factor 2.
    Same as Q = 37300 L^(8/9) d^(10/9); ISO/TS 16281 uses 35948 for the pair."""
    Es = E / (2 * (1 - nu ** 2))
    q = p0 ** 2 * np.pi * (Dw / 2) / Es      # N/mm, roller on a flat
    Q = q * L
    return 2 * 3.84e-5 * Q ** 0.9 / L ** 0.8, Q
