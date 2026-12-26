"""Geometry of an hourglass (globoidal) worm whose groove carries rolling elements.

World frame
    z : wheel axis (through the origin)      x : direction of the worm axis
    worm axis passes through (0, a, 0)       worm throat radius r1 = a - r2
Wheel angle th = 0 when the tooth sits at the throat; worm angle = ratio * th.

Only the *mid-surface* swept by the roller axes is modelled.  The worm flank and
the wheel flank are its parallel surfaces at -Dw/2 and +Dw/2, and parallel
surfaces keep normal distances, so the gap between the raceways minus Dw equals
the gap between the two mid-surfaces.  The roller diameter therefore does not
enter the conformity result; it only sets spacing, length and elastic approach.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Pair:
    a: float = 100.0          # centre distance, mm
    r1_ratio: float = 0.25    # throat pitch radius / centre distance
    ratio: float = 40.0       # worm turns per wheel turn (z2 / z1)
    starts: int = 1
    wrap: float = np.radians(20.0)   # half wrap angle on the wheel
    pa: float = np.radians(-20.0)    # flank angle; negative = wheel tooth narrower at its tip
                                     # (wheel material on the -T side, loaded face = min over th)
    carrier: str = "tooth"    # "tooth": rigid with wheel; "shoe": keeps its orientation
    wrap_from: float = None   # start of the working range; None = -wrap (whole worm), 0 = one half

    @property
    def lo(self): return -self.wrap if self.wrap_from is None else self.wrap_from
    @property
    def r1(self): return self.a * self.r1_ratio
    @property
    def r2(self): return self.a - self.r1
    @property
    def pitch(self): return 2 * np.pi * self.r2 / (self.ratio * self.starts)
    def rho(self, th): return self.a - self.r2 * np.cos(th)
    def lead(self, th):
        """Lead angle of the path relative to the worm at the wheel mid-plane."""
        return np.arctan2(self.r2,
                          self.ratio * self.rho(th))


def frame(p, th):
    """Centre P0, travel direction t, roller axis u, flank normal n (world), alpha = 0."""
    th = np.asarray(th, float)
    s, c, o = np.sin(th), np.cos(th), np.zeros_like(th)
    P0 = np.stack([p.r2 * s, p.r2 * c, o], -1)
    v = np.stack([-p.r2 * c, p.r2 * s, -p.ratio * p.rho(th)], -1)   # worm minus wheel
    t = v / np.linalg.norm(v, axis=-1, keepdims=True)
    er = np.stack([s, c, o], -1) if p.carrier == "tooth" else np.stack([o, o + 1, o], -1)
    m = np.cross(t, er); m /= np.linalg.norm(m, axis=-1, keepdims=True)
    e = np.cross(m, t)
    u = np.cos(p.pa) * e + np.sin(p.pa) * m
    return P0, t, u, np.cross(u, t)


def worm_mid_surface(p, thp, y, th):
    """World position at time th of the worm mid-surface point (thp, y)."""
    P0, _, u, _ = frame(p, thp)
    X = P0 + np.asarray(y)[..., None] * u
    d = p.ratio * (np.asarray(th) - thp)
    dy, dz = X[..., 1] - p.a, X[..., 2]
    return np.stack([X[..., 0], p.a + dy * np.cos(d) - dz * np.sin(d),
                     dy * np.sin(d) + dz * np.cos(d)], -1)


def to_carrier(p, X, th):
    """World -> (radial, tangential, axial) in the frame of the tooth or shoe."""
    s, c = np.sin(th), np.cos(th)
    if p.carrier == "tooth":
        return X[..., 0] * s + X[..., 1] * c - p.r2, X[..., 0] * c - X[..., 1] * s, X[..., 2]
    return X[..., 1] - p.r2 * c, X[..., 0] - p.r2 * s, X[..., 2]


def height(p, R, z, th, iters=12):
    """Tangential height T(R, z; th) of the worm mid-surface seen by the carrier."""
    R, z, th = np.broadcast_arrays(*(np.asarray(q, float) for q in (R, z, th)))
    y = R / np.cos(p.pa)
    thp = th + z / (p.ratio * p.rho(th))
    f = lambda q, w: to_carrier(p, worm_mid_surface(p, q, w, th), th)
    h1, h2 = 1e-6, 1e-4
    for _ in range(iters):
        r0, _, z0 = f(thp, y)
        ra, _, za = f(thp + h1, y); rb, _, zb = f(thp, y + h2)
        a11, a21 = (ra - r0) / h1, (za - z0) / h1
        a12, a22 = (rb - r0) / h2, (zb - z0) / h2
        D = a11 * a22 - a12 * a21
        e1, e2 = R - r0, z - z0
        thp = thp + (e1 * a22 - e2 * a12) / D
        y = y + (a11 * e2 - a21 * e1) / D
    r0, T, z0 = f(thp, y)
    if np.nanmax(np.abs(r0 - R) + np.abs(z0 - z)) > 1e-7:
        raise RuntimeError("no convergence")
    return T


def normal_factor(p, th):
    """Tangential height -> normal gap."""
    _, _, _, n = frame(p, th)
    s, c = np.sin(th), np.cos(th)
    tdir = np.stack([c, -s, 0 * s], -1) if p.carrier == "tooth" else np.stack([0*s+1, 0*s, 0*s], -1)
    return np.abs((n * tdir).sum(-1))
