"""Parameter sweep -> results.csv"""
import csv, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from geometry import Pair
from load_sharing import simulate, wheel_surface
from twist import twist, end_gap_if_flat_line, sliding, wedge

R = np.radians


def one(c):
    kind, a, i, wrap, Dw, L, pad, rr = c
    p = Pair(a=a, ratio=i, wrap=R(wrap), r1_ratio=rr, pa=R(-20.) if kind == "rigid" else 0.,
             carrier="tooth" if kind == "rigid" else "shoe")
    sw = {"rigid": "none", "shoe_1pivot": "none", "shoe_2pivot": "radial"}[kind]
    r = simulate(p, Dw, L, R(pad), swivel=sw)
    g = wheel_surface(p, L, R(pad), nz=61, nR=5, nth=41, swivel=sw)[5]
    g = g - g.min(axis=(1, 2), keepdims=True)
    return dict(carrier=kind, a_mm=a, ratio=i, wrap_deg=wrap, r1_over_a=rr, Dw_mm=Dw, L_mm=L, pad_half_deg=pad,
                pitch_mm=round(p.pitch, 2), max_gap_um=round(1e3 * g.max(), 1),
                rollers_in_pad=round(r["present_per_tooth"], 2),
                loaded_mean=round(r["loaded_per_tooth"], 2), loaded_min=round(r["loaded_min"], 2),
                loaded_share_pct=round(100 * r["loaded_per_tooth"] / r["present_per_tooth"], 0),
                peak_line_load=round(r["peak_line"], 2), approach_um=round(1e3 * r["delta_mean"], 2),
                ripple_um=round(1e3 * r["delta_ripple"], 2), teeth=round(r["teeth"], 2),
                twist_deg=round(float(twist(p, L, 0.)), 2),
                end_gap_um=round(float(end_gap_if_flat_line(p, Dw, L, 0.)), 2),
                sliding_pct=round(100 * float(sliding(p, L)), 1),
                chain_gap_pct=round(100 * (p.rho(p.wrap) / p.r1 - 1), 1))


def cases():
    for kind in ("rigid", "shoe_1pivot", "shoe_2pivot"):
        for i in (10, 20, 40, 60):
            for Dw, L in ((1.5, 1.5), (3, 3), (3, 6)):
                yield kind, 100., i, 20., Dw, L, 20., .25
        for a in (50., 200., 400.): yield kind, a, 20, 20., 3, 3, 20., .25
        for w in (5., 10., 15.): yield kind, 100., 40, w, 3, 3, 20., .25
        for rr in (.18, .35): yield kind, 100., 20, 20., 3, 3, 20., rr
        yield kind, 100., 20, 20., 3, 3, 30., .25


if __name__ == "__main__":
    with ProcessPoolExecutor(os.cpu_count()) as ex: rows = list(ex.map(one, cases()))
    with open("results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(*[r[k] for k in ("carrier","a_mm","ratio","wrap_deg","r1_over_a","Dw_mm","L_mm","pad_half_deg","max_gap_um","rollers_in_pad","loaded_mean","loaded_min","loaded_share_pct","peak_line_load","approach_um","ripple_um","chain_gap_pct")])
