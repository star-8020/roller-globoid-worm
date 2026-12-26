"""Roller twist, end gaps, wedge and residual sliding."""
import numpy as np
from geometry import Pair, frame, worm_mid_surface
from load_sharing import wheel_surface


def surface_normal(p, th, y):
    h = 1e-5
    a = worm_mid_surface(p, th + h, y, 0.) - worm_mid_surface(p, th - h, y, 0.)
    b = worm_mid_surface(p, th, y + h, 0.) - worm_mid_surface(p, th, y - h, 0.)
    n = np.cross(a, b); return n / np.linalg.norm(n)


def twist(p, L, th):
    """Angle between the raceway normals at the two roller ends (deg)."""
    n1, n2 = (surface_normal(p, th, np.float64(s * L / 2)) for s in (-1, 1))
    return np.degrees(np.arccos(np.clip(n1 @ n2, -1, 1)))


def end_gap_if_flat_line(p, Dw, L, th):
    """End gap when the roller is asked to follow the twist: r * tau^2 * (L/2)^2 / 2 (um)."""
    tau = np.radians(twist(p, L, th)) / L
    return 1e3 * (Dw / 2) * tau ** 2 * (L / 2) ** 2 / 2


def sliding(p, L, th=0.0):
    """Mean |sliding| / surface speed, both contacts together, straight roller at the mid-plane."""
    y = np.linspace(-L / 2, L / 2, 201)
    P0, t, u, _ = frame(p, th)
    X = P0 + y[:, None] * u
    r = X - np.array([0, p.a, 0])
    v = p.ratio * np.cross([1., 0, 0], r) - (np.cross([0, 0, -1.], X) if p.carrier == "tooth"
                                             else np.cross([0, 0, -1.], P0))
    roll = (v @ t).mean()
    return np.linalg.norm(v - roll * t, axis=1).mean() / abs(roll)


def wedge(p, L, zone_angle, half_angle=np.radians(12), swivel="none"):
    """Largest slope of the gap along the roller within +-zone_angle, arcmin."""
    th, z, R, F, H, G = wheel_surface(p, L, half_angle, nz=81, nR=7, nth=41, swivel=swivel)
    w = (G[:, :, -1] - G[:, :, 0]) / (R[-1] - R[0])
    k = np.abs(z) <= p.r1 * np.sin(zone_angle)
    return np.degrees(np.abs(w[:, k]).max()) * 60


if __name__ == "__main__":
    print("ratio  L   twist throat/end(deg)  end gap um (Dw=3)  sliding %  wedge arcmin (rigid tooth, +-1.5 mm)")
    for i in (10, 20, 40, 60):
        for L in (2, 3, 5, 8):
            p = Pair(ratio=i); w = p.wrap
            print(f"{i:4d} {L:3d}   {twist(p,L,0.):5.2f} / {twist(p,L,w):5.2f}        "
                  f"{end_gap_if_flat_line(p,3,L,0.):6.2f}        {100*sliding(p,L):5.1f}     {wedge(p,L,1.5/p.r1):6.1f}")
