"""Can the undivided worm be lifted straight off the wheel (along the wheel radius at the throat)?
Gap between roller row and tooth flank while the worm is lifted by u; negative = interference."""
import numpy as np
from capacity import Design
from geometry import height, normal_factor
from load_sharing import wheel_surface
from scipy.interpolate import RectBivariateSpline
def lift(d, us, nth=15):
    p = d.pair(); th, z, R, F, H, G = wheel_surface(p, 2*d.L, np.radians(d.half), nz=41, nR=33, nth=61)   # flank, extended in height
    Ht = RectBivariateSpline(z, R, H); L2 = d.L/2*np.cos(p.pa); out = []
    for u in us:
        g = []
        for t in np.linspace(-p.wrap, p.wrap, nth):
            c, s = np.cos(t), np.sin(t); Rw = np.linspace(-L2, L2, 9)                     # depth on the roller row, carried by the worm
            zz = z[::4]; ZZ, RR = np.meshgrid(zz, Rw, indexing="ij"); rr = p.r1 - RR
            rad = p.a - np.sqrt(rr**2 - ZZ**2) - p.r2
            T = height(p, rad, ZZ, t)*normal_factor(p, t) - u*s*normal_factor(p, t)
            depth = RR + u*c                                                              # moves towards the tip of the tooth
            ok = depth <= L2 + .005*p.a
            if ok.any(): g.append(np.where(ok, T - Ht.ev(ZZ, depth), 9.).min())
        out.append(min(g) if g else 9.)
    return np.array(out)
if __name__ == "__main__":
    us = np.array([0, .01, .05, .2, .5, 1, 2, 4, 6, 8, 10, 11.5])
    print("lift mm", us)
    for wrap, pa in ((15, 15), (15, 17), (15, 20), (12, 15), (20, 20)):
        for z1 in (1, 2):
            d = Design(a=200., r1=.25, z2=40, z1=z1, pa=pa, wrap=wrap, D=4, L=12); print(wrap, pa, z1, np.round(1e3*lift(d, us)).astype(int), "um", flush=True)
