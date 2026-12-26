"""Discrete rollers between a rigid worm and a rigid wheel (slice model).

Rollers sit at equal *worm angles*; that is the only spacing at which a full
chain can move at half the worm speed everywhere, because the path is longer per
turn at the ends of an hourglass worm than at its throat."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq
from geometry import height, normal_factor
from contact import elastic_approach


def wheel_surface(p, L, half_angle, nz=121, nR=9, nth=61, swivel="none"):
    """Height family on a fixed carrier grid (R, z); returns grid, family, envelope, gap."""
    th = np.linspace(p.lo, p.wrap, nth)
    zmax = p.r1 * np.sin(half_angle)
    z = np.linspace(-zmax, zmax, nz)
    R = np.linspace(-L / 2, L / 2, nR) * np.cos(p.pa)
    # rows are followed at constant depth measured from the groove, i.e. on arcs
    F = np.empty((nth, nz, nR))
    for k, t in enumerate(th):
        rr = p.r1 - R[None, :]
        arc = p.a - np.sqrt(rr ** 2 - z[:, None] ** 2) - p.r2      # conforming to throat
        F[k] = height(p, arc, z[:, None], t) * normal_factor(p, t)
    if swivel != "none":
        ZZ, RR = np.meshgrid(z, R, indexing="ij")
        cols = [np.ones(ZZ.size), ZZ.ravel()] + ([RR.ravel()] if swivel == "ball" else [])
        B = np.stack(cols, 1)
        ref = F[nth // 2]
        for k in range(nth):
            d = (F[k] - ref).ravel()
            F[k] -= (B @ np.linalg.lstsq(B, d, rcond=None)[0]).reshape(nz, nR)
    H = F.min(0)
    G = F - H
    return th, z, R, F, H, G


def seat(d, g, zz, k):
    """Slice loads of one shoe that is free to swivel about its radial pivot.

    The shoe turns until the moment about the pivot is zero.  The moment is
    monotonic in the swivel angle b, so a bisection finds it."""
    lo, hi = -0.02, 0.02
    for _ in range(40):
        b = 0.5 * (lo + hi)
        q = k * np.clip(d - g - b * zz[:, None], 0, None) ** (10 / 9)
        m = (q * zz[:, None]).sum()
        if m > 0: lo = b
        else: hi = b
    return q


def simulate(p, Dw, L, half_angle, p0=2000.0, swivel="none", fill=1.03, G=None, nphi=240,
             free_seat=False):
    """free_seat: shoes find their swivel angle from zero moment under load instead of
    being set to the least-squares position (slower, used as a check)."""
    th, z, R, F, H, G0 = wheel_surface(p, L, half_angle, swivel=swivel)
    if G is None: G = G0
    G = G - G.min(axis=(1, 2), keepdims=True)
    f = RegularGridInterpolator((th, z, R), G, bounds_error=False, fill_value=1.0)
    beta = fill * Dw / p.r1
    d0, Q0 = elastic_approach(Dw, L, p0)
    z2 = int(round(p.ratio * p.starts)); tp = 2 * np.pi / z2
    j = np.arange(-z2, z2 + 1)
    kmax = int(half_angle / beta) + 2
    k = np.arange(-kmax, kmax + 1)
    out = []
    k_sl = Q0 / d0 ** (10 / 9) / len(R)
    for x in np.linspace(0, 1, nphi, endpoint=False):
        tj = (j + x) * tp; tj = tj[(tj >= p.lo) & (tj <= p.wrap)]
        phi = p.ratio * tj
        al = k[None] * beta + np.mod(phi / 2, beta)[:, None]
        ok = np.abs(al) <= half_angle
        TJ = np.broadcast_to(tj[:, None], al.shape)[ok]
        zz = p.r1 * np.sin(al[ok])
        P = np.stack(np.broadcast_arrays(TJ[:, None], zz[:, None], R[None]), -1)
        g = f(P)
        out.append((len(tj), g, TJ, zz))
    nt = np.mean([o[0] for o in out])
    Ftot = nt * Q0                      # one fully loaded roller per engaged tooth
    res = []
    for n, g, TJ, zz in out:
        def loads(d):
            if not free_seat: return k_sl * np.clip(d - g, 0, None) ** (10 / 9)
            q = np.empty_like(g)
            for t in np.unique(TJ):
                i = TJ == t; q[i] = seat(d, g[i], zz[i], k_sl)
            return q
        d = brentq(lambda d: loads(d).sum() - Ftot, 0, 0.5, xtol=1e-7)
        q = loads(d)
        Qr = q.sum(1)
        res.append((d, (Qr > 0.1 * Q0).sum() / n, Qr.max() / Q0, len(g) / n, 0., q.max()*len(R)/Q0))
    r = np.array(res)
    return dict(teeth=nt, delta_mean=r[:, 0].mean(), delta_ripple=np.ptp(r[:, 0]),
                loaded_per_tooth=r[:, 1].mean(), loaded_min=r[:, 1].min(),
                present_per_tooth=r[:, 3].mean(), peak_load=r[:, 2].max(), peak_line=r[:,5].max(),
                Q0=Q0, delta0=d0, single=nt)
