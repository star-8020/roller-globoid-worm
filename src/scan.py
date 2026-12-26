import sys, numpy as np, itertools, csv
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from capacity import *

def tips(a, r1, z2, wrap, pa, D, L):
    """Width left at tooth tip + thread tip (mm), at the narrow end of the worm, shared equally."""
    p = 2*np.pi*a*(1-r1)/z2*np.cos(np.radians(wrap)); h = L + .01*a; t = np.radians(pa)
    return (p - 2*D/np.cos(t) - 2*h*np.tan(t))/2, p

def one(d):
    g = gap_field(d); r = capacity(d, g); return asdict(d) | {k: round(float(v), 3) for k, v in r.items()}

def rollers():
    for z2, r1, pa in itertools.product((20, 30, 40, 60), (.25, .35), (15., 20.)):
        p0 = 2*np.pi*100*(1-r1)/z2
        for D in (1., 1.5, 2., 3., 4., 5., 6.):
            for ld in (1., 1.5, 2., 3.):
                L = D*ld; w, p = tips(100., r1, z2, pa, pa, D, L)
                if w < .12*p0 or L > .32*r1*100: continue
                yield Design(r1=r1, z2=z2, pa=pa, wrap=pa, D=D, L=L)

def balls():
    for z2, r1, wr in itertools.product((20, 30, 40, 60), (.25, .35), (15., 20.)):
        p0 = 2*np.pi*100*(1-r1)/z2
        for f in (.35, .5, .6):
            D = round(f*p0, 2)
            if D > .32*r1*100*1.3: continue
            yield Design(r1=r1, z2=z2, pa=45., wrap=wr, D=D, L=0., kind="ball")

if __name__ == "__main__":
    ds = list(rollers()) + list(balls()); print(len(ds))
    with ProcessPoolExecutor(4) as ex: rows = list(ex.map(one, ds, chunksize=8))
    w = csv.DictWriter(open("scan.csv", "w"), rows[0].keys()); w.writeheader(); w.writerows(rows)
    for kind in ("roller", "ball"):
        for z2 in (20, 30, 40, 60):
            s = sorted([r for r in rows if r["kind"] == kind and r["z2"] == z2], key=lambda r: -r["T2"])[:3]
            for r in s: print(kind, z2, {k: r[k] for k in ("r1","pa","wrap","D","L","T2","rollers","teeth","per_tooth","equiv","dref","F_mean","F")})
