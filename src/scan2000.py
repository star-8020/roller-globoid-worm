"""Design search at the working pressure (2000 MPa rollers, 2100 MPa balls)."""
import itertools, numpy as np
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from scan import one, tips
from capacity import *

def cases():
    for z2, r1, w in itertools.product((20, 30, 40, 60, 80), (.2, .25, .35), (7.5, 10., 15., 20.)):
        pa = max(15., w); p0 = 2*np.pi*100*(1-r1)/z2
        if 2*w < 1.5*360/z2: continue                         # at least about 1.5 teeth in mesh
        for D in (.75, 1., 1.5, 2., 3., 4., 5.):
            for ld in (1.5, 3., 4.):
                L = D*ld; t, _ = tips(100., r1, z2, w, pa, D, L)
                if t >= .12*p0 and L <= .32*r1*100: yield Design(r1=r1, z2=z2, pa=pa, wrap=w, D=D, L=L, press=.5)
        for f in (.35, .5, .6):
            if f*p0 <= .4*r1*100: yield Design(r1=r1, z2=z2, pa=45., wrap=w, D=round(f*p0, 2), L=0., kind="ball", press=.5)

if __name__ == "__main__":
    ds = list(cases())
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(one, ds, chunksize=8)); top = []
        for kind in ("roller", "ball"):
            for z2 in (20, 30, 40, 60, 80):
                i = sorted([k for k, r in enumerate(rows) if r["kind"] == kind and r["z2"] == z2], key=lambda k: -rows[k]["T2"])[:3 if kind == "roller" else 2]
                top += [replace(ds[k], press=.5) for k in i]
        print(len(ds), "designs")
        for r in ex.map(one, top): print(r["kind"], *[f"{k}={r[k]}" for k in ("z2", "r1", "pa", "wrap", "D", "L", "T2", "per_tooth", "rollers", "teeth")], flush=True)
