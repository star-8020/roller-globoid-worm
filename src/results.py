"""Torque table (capacity.csv). Searched flanks are stored in flanks.json; run with --search to look for them again (minutes)."""
import csv, json, os, sys
import numpy as np
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
from capacity import Design
from flank import Loop, search
HERE = os.path.dirname(os.path.abspath(__file__)); FLANKS = {k: np.array(v) for k, v in json.load(open(os.path.join(HERE, "flanks.json"))).items()}
R40 = Design(z2=40, pa=15, wrap=15, D=2, L=6, half=20., press=.5); R20 = Design(z2=20, pa=20, wrap=20, D=3, L=9, r1=.35, half=20., press=.5)
BIG = Design(a=200., r1=.3, z2=40, z1=2, pa=17., wrap=15., D=4, L=12, half=30., press=.5)
DESIGNS = {"R40": R40, "R20": R20, "B40": Design(z2=40, pa=45, wrap=20, D=7.07, L=.02, kind="ball", press=.5), "B20": Design(z2=20, pa=45, wrap=20, D=12.25, L=.02, r1=.35, kind="ball", press=.5),
           "R40 divided": replace(R40, split=True), "R20 divided": replace(R20, split=True), "R40 4000": replace(R40, press=1.), "R20 4000": replace(R20, press=1.), "R40 divided 4000": replace(R40, split=True, press=1.),
           "wheel 320": Design(a=200., r1=.26, z2=40, z1=2, pa=16., wrap=15., D=4., L=10.4, half=28., press=.5), "wheel 420": replace(BIG, a=300., D=6, L=18), "wheel 280": BIG}


def tolerance(name, err_um, trials=12):
    """Mean capacity when every tooth flank is off by a random +-err_um."""
    d = DESIGNS[name]; L = Loop(d, (None, FLANKS[name]), False, 60); tp = 2*np.pi/d.z2; out = []
    ct = np.cos(L.p.pa)*np.cos(np.arctan(L.p.r2/(L.p.ratio*L.p.r1)))*L.p.r2/1e3
    for s in range(trials):
        e = np.random.default_rng(s).uniform(-err_um, err_um, 400)/1e3; F = []
        for i, g in enumerate(L.g): q = g + e[np.round(L.T[i]/tp - i/60).astype(int) + 100][:, None]; F.append((L.k*np.clip(q.min() + L.dref - q, 0, None)**L.ex).sum())
        out.append(min(F)*ct)
    return np.mean(out)


def row(n): c = Loop(DESIGNS[n], (None, FLANKS[n]), False, 90).cap(); return dict(design=n, T2=round(float(c[0]), 1), T2_mean=round(float(c[1]), 1), loaded_rollers=round(float(c[2]), 1))
def seek(a): return a[0], search((DESIGNS[a[0]], a[1]))


if __name__ == "__main__":
    with ProcessPoolExecutor() as ex:
        if "--search" in sys.argv:
            best = {}
            for n, r in ex.map(seek, [(n, s) for s in (0, 1) for n in DESIGNS]):
                if n not in best or r[3] + .3*r[4] > best[n][3] + .3*best[n][4]: best[n] = r
            FLANKS.update({n: r[-1] for n, r in best.items()}); json.dump({n: [round(float(x), 9) for x in v] for n, v in FLANKS.items()}, open("flanks.json", "w"), indent=0)
        rows = list(ex.map(row, DESIGNS))
        rows += [dict(design=n, T2=v, T2_mean="", loaded_rollers="") for n, v in (("S40", 771.9), ("S20", 754.6))]      # pivoted shoes, from the plain model with capacity.capacity()
        w = csv.DictWriter(open("capacity.csv", "w"), rows[0].keys()); w.writeheader(); w.writerows(rows)
        for r in rows: print(r)
    for n, e in (("R40", 5.), ("R20", 5.), ("wheel 320", 3.), ("wheel 320", 5.)): print(n, f"tooth error +-{e:.0f} um: {tolerance(n, 0.):.0f} -> {tolerance(n, e):.0f} N m")
