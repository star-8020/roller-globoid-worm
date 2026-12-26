"""Second, independent route to the gap numbers.

Nothing is imported from geometry.py except the parameter container.  The worm
surface is rebuilt from 4x4 transforms in worm axes, and an exact 3-D
closest-point search replaces the height-field solution.  Points are tested on
the surface and 10 um away from it.  A second check compares the curvature of
the gap with the closed form (sin(wrap) - sin(th)) / rho."""
import sys
import numpy as np
from scipy.optimize import least_squares
from geometry import Pair
from load_sharing import wheel_surface


def Rx(q): c, s = np.cos(q), np.sin(q); return np.array([[1,0,0,0],[0,c,-s,0],[0,s,c,0],[0,0,0,1.]])
def Rz(q): c, s = np.cos(q), np.sin(q); return np.array([[c,-s,0,0],[s,c,0,0],[0,0,1,0],[0,0,0,1.]])
def Tr(x, y, z): M = np.eye(4); M[:3, 3] = x, y, z; return M


def worm_line_point(p, q, y):
    """Point y on the roller axis that is at the mid-plane at wheel angle q, in WORM axes."""
    rho = p.a - p.r2 * np.cos(q)
    lam = np.arctan(p.r2 / (p.ratio * rho))
    tilt = 0.0 if p.carrier == "tooth" else q          # orientation relative to the wheel radius
    # wheel axes at angle q: e_t tangential, e_r radial, e_z axial
    et, er, ez = np.array([1., 0, 0]), np.array([0, 1., 0]), np.array([0, 0, 1.])
    t = -(np.sin(lam) * et + np.cos(lam) * ez)
    e0 = np.cos(tilt) * er + np.sin(tilt) * (-et)
    m = np.cross(t, e0); m /= np.linalg.norm(m)
    u = np.cos(p.pa) * np.cross(m, t) + np.sin(p.pa) * m
    loc = np.append(np.array([0, p.r2, 0]) + y * u, 1.0)
    return (Rx(-p.ratio * q) @ Tr(0, -p.a, 0) @ Rz(-q) @ loc)[:3]


def worm_flank(p, q, y, off):
    h = 1e-5
    a = worm_line_point(p, q + h, y) - worm_line_point(p, q - h, y)
    b = worm_line_point(p, q, y + h) - worm_line_point(p, q, y - h)
    n = np.cross(a, b); n /= np.linalg.norm(n)
    n *= np.sign(n[0])
    return worm_line_point(p, q, y) + off * n, n


def carrier_to_worm(p, th, P):
    """P = (radial, tangential, axial) from the pitch point in carrier axes."""
    r, t, z = P
    if p.carrier == "tooth":
        W = Rz(-th) @ np.array([t, p.r2 + r, z, 1.0])
    else:
        W = np.array([p.r2 * np.sin(th) + t, p.r2 * np.cos(th) + r, z, 1.0])
    return (Rx(-p.ratio * th) @ Tr(0, -p.a, 0) @ W)[:3]


def distance(p, th, P, off):
    X = carrier_to_worm(p, th, P)
    q0 = th + P[2] / (p.ratio * (p.a - p.r2 * np.cos(th)))
    f = lambda v: worm_flank(p, q0 + v[0] / (p.ratio * p.r1), v[1], off)[0] - X
    r = least_squares(f, [0.0, P[0]], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    S, n = worm_flank(p, q0 + r.x[0] / (p.ratio * p.r1), r.x[1], off)
    return float((S - X) @ n)


def main(quick=False):
    worst = 0
    for carrier, i, pa in (("tooth", 20, -20), ("tooth", 40, -15), ("tooth", 10, -14.5), ("shoe", 20, 0)):
        p = Pair(ratio=i, pa=np.radians(pa), carrier=carrier)
        th, z, R, F, H, G = wheel_surface(p, 3.0, np.radians(15), nz=31, nR=3, nth=21)
        n = np.array([normal_x(p, t) for t in th])
        rng = np.random.default_rng(1)
        errs = []
        for _ in range(12 if quick else 60):
            k, a, b = rng.integers(21), rng.integers(31), rng.integers(3)
            # gap of the fast model at one (th, z, R): place the wheel point at tangential T0
            rr = p.r1 - R[b]; rad = p.a - np.sqrt(rr**2 - z[a]**2) - p.r2
            T = F[k, a, b] / n[k]
            for extra in (0.0, 0.01):                 # on the surface, then 10 um away from it
                d = distance(p, th[k], (rad, T - extra, z[a]), 0.0)
                errs.append(d - extra * n[k])
        e = np.abs(errs).max() * 1e3
        worst = max(worst, e)
        print(f"{carrier:5s} i={i:3d} pa={pa:4.1f}: largest disagreement {e:.4f} um over {len(errs)} points")
    # closed-form check: extra lengthwise curvature between two wheel angles at the mid-plane
    p = Pair(ratio=40, pa=0.0)
    from geometry import height
    h = 0.05
    k = lambda t: (height(p, 0., h, t) - 2 * height(p, 0., 0., t) + height(p, 0., -h, t)) / h**2
    for deg in (-20, -10, 10, 20):
        t = np.radians(deg); num = float(k(t) - k(0.0)); ana = -np.sin(t) / p.rho(t)
        print(f"curvature at {deg:4d} deg: numeric {num:+.6f}, closed form {ana:+.6f} 1/mm")
    return worst


def normal_x(p, th):
    rho = p.a - p.r2 * np.cos(th); lam = np.arctan(p.r2 / (p.ratio * rho))
    if p.carrier == "tooth": return np.cos(lam) * np.cos(p.pa)
    t = -np.array([np.sin(lam) * np.cos(th), -np.sin(lam) * np.sin(th), np.cos(lam)])
    m = np.cross(t, [0, 1., 0]); m /= np.linalg.norm(m)
    u = np.cos(p.pa) * np.cross(m, t) + np.sin(p.pa) * m
    return abs(np.cross(u, t)[0])


if __name__ == "__main__":
    sys.exit(int(main("--quick" in sys.argv) > 0.5))
