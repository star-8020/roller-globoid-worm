"""Undivided worm, two loops on opposite tooth flanks, one loop with rollers thicker by e.

Every tooth is squeezed between its own two rows, so the preload closes inside worm and
tooth and puts no mean thrust on the shaft. The flanks are those of flank.py; the
second loop is the mirror image of the first."""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from flank import Loop
from results import DESIGNS, FLANKS


def state(A, B, i, e, F):
    """Normal shift x of the wheel under net normal force F with oversize e (all mm, N)."""
    h = lambda x: A.F(i, e/2+x) - B.F(i, e/2-x) - F
    return brentq(h, -.2, .2, xtol=1e-9)


def study(name, over=(0, 2, 4, 6, 8, 10)):
    d, fld = DESIGNS[name], (None, FLANKS[name]); p = d.pair(); A, B = Loop(d, fld, False, 60), Loop(d, fld, True, 60); n = len(A.g)
    arm = p.r2*np.cos(p.pa)*np.cos(p.lead(0.))/1e3; pmax = 4000*d.press; rows = []
    for e in over:
        e = e/1e3; X0 = [state(A, B, i, e, 0.) for i in range(n)]
        pre = np.array([A.F(i, e/2+x) for i, x in enumerate(X0)])
        pk0 = max(max(A.peak(i, e/2+x), B.peak(i, e/2-x)) for i, x in enumerate(X0))
        # largest net force with the most loaded slice at the reference pressure
        cap = []
        for i in range(n): m = A.g[i].min() + A.dref; cap.append(A.F(i, m) - B.F(i, e - m))
        un = np.mean([A.F(i, e) for i in range(n)])
        dF = .05*min(cap); s = np.mean([2*dF/(state(A, B, i, e, dF) - state(A, B, i, e, -dF)) for i in range(n)])
        kt = s*(np.cos(p.pa)*np.cos(p.lead(0.)))**2*p.r2**2/1e3      # N m / rad
        rows.append(dict(e=e*1e3, preload_N=pre.mean(), pressure=pmax*pk0**.5, T_cap=min(cap)*arm, T_unload=un*arm,
                         k_Nm_per_arcsec=kt*np.pi/648000, ripple_arcsec=np.ptp(X0)/(p.r2*np.cos(p.pa)*np.cos(p.lead(0.)))*648000/np.pi))
    return d, rows


if __name__ == "__main__":
    import csv; out = []
    with ProcessPoolExecutor(4) as ex:
        for d, rows in ex.map(study, ['R40', 'R20']):
            print(f"z2={d.z2} D={d.D} L={d.L} a={d.a}")
            for r in rows: print("  ", {k: round(float(v), 2) for k, v in r.items()}); out.append(dict(z2=d.z2, **{k: round(float(v), 3) for k, v in r.items()}))
    w = csv.DictWriter(open("oversize.csv", "w"), out[0].keys()); w.writeheader(); w.writerows(out)
