"""One-piece wheel with tapered teeth: how much force can roller or ball rows carry?

Sign convention: a tooth that is narrower at its tip has pa < 0 on the flank
treated here (wheel material on the -T side, loaded face H = min over th).

Capacity = tangential force at which the most loaded contact just reaches the
static reference pressure of ISO 76 (4000 MPa line contact, 4200 MPa ball
contact), in the worst mesh phase, all teeth in mesh counted."""
from dataclasses import dataclass
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.special import ellipk, ellipe
from scipy.optimize import brentq
from geometry import Pair, normal_factor
from contact import elastic_approach
from load_sharing import wheel_surface

PL, PB = 4000.0, 4200.0
E_ = 206e3 / (1 - .3 ** 2)            # E' for equal steels: 2/E' = 2(1-nu^2)/E -> contact modulus E_/2


def ball_reference(D, f=0.54, p0=PB):
    """Load and approach (both raceways) of one ball at Hertz pressure p0, groove conformity f."""
    A, B = 1 / D, 1 / D - 1 / (2 * f * D)           # half-curvatures, rolling and transverse
    g = lambda k: ((ellipe(1 - k**2) / k**2 - ellipk(1 - k**2)) / (ellipk(1 - k**2) - ellipe(1 - k**2))) - A / B
    k = brentq(g, 1e-3, .999)                      # b/a, minor / major
    e2 = 1 - k * k; Es = E_ / 2
    # a^3 = 3 Q E(e) / (2 pi k^2 (A+B)... ) solved through p0 = 3Q/(2 pi a b)
    # semi-axes: a = (3 k'^2 E Q /(2 pi (A+B) Es))^(1/3) with k'=1/k
    c = (3 * ellipe(e2) / (k * k * 2 * np.pi * (A + B) * Es))
    # p0 = 3Q/(2 pi k a^2), a = (c Q)^(1/3)
    Q = (p0 * 2 * np.pi * k * c ** (2 / 3) / 3) ** 3
    a = (c * Q) ** (1 / 3)
    d = 3 * Q * ellipk(e2) / (2 * np.pi * a * Es)
    return 2 * d, Q


@dataclass
class Design:
    a: float = 100.; r1: float = .25; z2: int = 40; z1: int = 1
    wrap: float = 20.; pa: float = 20.          # deg, pa as drawn (positive = tooth narrower at tip)
    D: float = 3.; L: float = 6.; half: float = 20.
    kind: str = "roller"; crown: float = 0.; fill: float = 1.05
    split: bool = False     # worm divided at the throat: each load direction uses one half
    press: float = 1.0      # share of the static reference pressure (0.5 = 2000 / 2100 MPa)

    def pair(s):
        return Pair(a=s.a, r1_ratio=s.r1, ratio=s.z2 / s.z1, starts=s.z1, wrap=np.radians(s.wrap),
                    pa=-np.radians(s.pa), carrier="tooth",
                    wrap_from=0. if s.split else None)


def gap_field(d):
    p = d.pair(); L = d.L if d.kind == "roller" else .02
    nR = 5 if d.kind == "roller" else 2
    th, z, R, F, H, G = wheel_surface(p, L, np.radians(d.half), nz=101, nR=nR, nth=41)
    G = G - G.min(axis=(1, 2), keepdims=True)          # plain envelope flank; the searched flank is in flank.py
    return p, th, z, R, G


def d0q0(d):
    if d.kind == "ball": return ball_reference(d.D, p0=PB * d.press)
    return elastic_approach(d.D, d.L, PL * d.press)


def capacity(d, field=None, nphi=90):
    p, th, z, R, G = field or gap_field(d)
    f = RegularGridInterpolator((th, z, R), G, bounds_error=False, fill_value=9.)
    dref, Q = d0q0(d); ex = 1.5 if d.kind == "ball" else 10 / 9
    ys = np.linspace(R[0], R[-1], 9) if d.kind == "roller" else np.array([0.])
    crown = d.crown * (2 * ys / d.L) ** 4 if d.kind == "roller" else 0. * ys
    k = Q / dref ** ex / len(ys)
    tp = 2 * np.pi / d.z2; j = np.arange(-d.z2, d.z2 + 1); beta = d.fill * d.D / p.r1; h = np.radians(d.half)
    kk = np.arange(-int(h / beta) - 2, int(h / beta) + 3)
    F, n, nt = [], [], []
    for x in np.linspace(0, 1, nphi, endpoint=False):
        t = (j + x) * tp; t = t[(t >= p.lo) & (t <= p.wrap)]
        if not len(t): F.append(0.); n.append(0); nt.append(0); continue
        al = kk[None] * beta + np.mod(p.ratio * t / 2 + .37 * np.arange(len(t))[:] * 0, beta)[:, None]
        ok = np.abs(al) <= h
        T = np.broadcast_to(t[:, None], al.shape)[ok]; Z = p.r1 * np.sin(al[ok])
        g = f(np.stack(np.broadcast_arrays(T[:, None], Z[:, None], ys[None]), -1)) + crown
        dl = g.min() + dref
        q = k * np.clip(dl - g, 0, None) ** ex
        F.append(q.sum()); n.append((q.sum(1) > .02 * Q).sum()); nt.append(len(t))
    F = np.array(F); i = F.argmin()
    ct = float(np.cos(np.arctan(1 / p.ratio * p.r2 / p.r1)) * np.cos(abs(p.pa)))
    return dict(F=F.min() * ct, F_mean=F.mean() * ct, T2=F.min() * ct * p.r2 / 1e3, rollers=np.mean(n), teeth=np.mean(nt),
                per_tooth=np.mean(n) / np.mean(nt), Q=Q, dref=dref * 1e3, equiv=F.min() / Q)


if __name__ == "__main__":
    print("ball reference 3.175 mm, f=0.53:", ball_reference(3.175))
