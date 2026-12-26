"""Table size: torque, preload, stiffness, raceway life (ISO 281 type, see flank.damage), tooth stress, speed, and
deflection at 5 kN x 400 mm without a clamp. Run with PYTHONPATH=.. """
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from flank import Loop
from results import DESIGNS, FLANKS
E = 206e3; ROLL = {"wheel 320": 11.8}                          # length of the bought roller; only 10.4 mm of it are counted as contact


def tooth(d, lr=None):
    """Tip width shared equally between tooth and thread (narrow end); returns tooth and thread root widths, height."""
    pn = 2*np.pi*d.a*(1-d.r1)/d.z2*np.cos(np.radians(d.wrap)); h = (d.L + .01*d.a) if lr is None else lr + 1.4; t = np.radians(d.pa)
    tip = (pn - 2*d.D/np.cos(t) - 2*h*np.tan(t))/2
    return tip, tip + 2*h*np.tan(t), h


def evaluate(name, over, torques=(500., 1000., 2000., 3000.)):
    d, fld = DESIGNS[name], (None, FLANKS[name]); p = d.pair(); A, B = Loop(d, fld, False, 60), Loop(d, fld, True, 60); n = A.nphi
    lead = np.arctan(p.r2/(p.ratio*p.r1)); ct = np.cos(p.pa)*np.cos(lead); arm = p.r2*ct/1e3; e = over/1e3; pm = 4000*d.press
    def X(F): return [brentq(lambda x: A.F(i, e/2+x) - B.F(i, e/2-x) - F, -.4, .4, xtol=1e-8) for i in range(n)]
    pk = lambda L, i, x: pm*(L.q(i, x).max()*L.ns/L.Q)**.5
    X0 = X(0.); out = dict(preload=np.mean([A.F(i, e/2+x) for i, x in enumerate(X0)]), p0=max(max(pk(A, i, e/2+x), pk(B, i, e/2-x)) for i, x in enumerate(X0)))
    m = [g.min() + A.dref for g in A.g]; out["T2000"] = min(A.F(i, u) - B.F(i, e-u) for i, u in enumerate(m))*arm*(1 if d.press == .5 else np.nan)
    dF = 20/arm; u, v = X(dF), X(-dF); kc = np.mean([2*dF/(a-b) for a, b in zip(u, v)])*ct**2          # N/mm tangential
    out["kc"] = kc*p.r2**2/1e3*np.pi/648000                                                         # N m/arcsec, contacts only
    # tooth and thread as short tapered cantilevers (root width, shear included), width = loaded arc + height
    tip, root, h = tooth(d, ROLL.get(name)); w = 2*p.r1*np.sin(np.radians(d.half)); tm = (tip+root)/2; lh = h/2
    kt = 1/(4*lh**3/(E*w*tm**3) + 1.2*lh/(E/2.6*w*tm)) ; nt = A.p.wrap*2/(2*np.pi/d.z2); ks = nt*kt/2           # tooth + thread in series
    out["kt"] = ks*p.r2**2/1e3*np.pi/648000
    out["life"], out["press"], out["sig"] = {}, {}, {}
    for T in torques:
        x = X(T/arm); out["press"][T] = max(max(pk(A, i, e/2+y), pk(B, i, e/2-y)) for i, y in enumerate(x))
        D = sum(A.damage([e/2+y for y in x])) + sum(B.damage([e/2-y for y in x])); out["life"][T] = D**(-8/9)
        ft = max(max(A.q(i, e/2+y)[A.T[i] == t].sum() for t in np.unique(A.T[i])) for i, y in enumerate(x))*np.cos(p.pa)
        out["sig"][T] = 6*ft*lh/(w*root**2)
    out |= dict(tip=tip, root=root, h=h, teeth=nt, lead=np.degrees(lead)); return d, out


def rpm(d, v=4.):
    r2, i = d.a*(1-d.r1), d.z2/d.z1; r = d.a - r2*np.cos(np.radians(d.wrap)); return v*1e3/np.hypot(i*r, r2)*30/np.pi


def show(d, o):
    print(f"a={d.a:.0f} z={d.z2}/{d.z1} r1={d.r1} wrap={d.wrap:.0f} pa={d.pa:.0f} D={d.D}x{d.L} half={d.half:.0f}: T@2000={o['T2000']:.0f} pre={o['preload']:.0f}N p0={o['p0']:.0f} kc={o['kc']:.0f} kteeth={o['kt']:.0f} tip={o['tip']:.1f} root={o['root']:.1f} rpm4={rpm(d):.0f}")
    print("    ", {int(T): (int(o['press'][T]), f"{o['life'][T]:.1e} rev", f"{o['sig'][T]:.0f}MPa") for T in o['life']}, flush=True)


def rough(c):
    """2000 N m: extra um, pressure, torque at which the other row lifts, stiffness parts, deflection at 400 mm."""
    name, worms, kax = c; d, fld = DESIGNS[name], (None, FLANKS[name]); p = d.pair(); n = 60; A, B = Loop(d, fld, False, n), Loop(d, fld, True, n); out = []
    ct = np.cos(p.pa)*np.cos(np.arctan(p.r2/(p.ratio*p.r1))); arm = p.r2*ct/1e3; tip, root, h = tooth(d, ROLL.get(name)); w = 2*p.r1*np.sin(np.radians(d.half)); tm, lh = (tip+root)/2, h/2
    kb = 2*p.wrap/(2*np.pi/d.z2)/2/(4*lh**3/(E*w*tm**3) + 1.2*lh/(E/2.6*w*tm)); ka = kax*1e3*d.a/200; u = lambda k: k*worms*p.r2**2/1e3*np.pi/648000; T = 2000./worms
    for e in np.array((.001, .002, .003, .004))*d.D:
        X = lambda F: [brentq(lambda x: A.F(i, e/2+x) - B.F(i, e/2-x) - F, -.6, .6, xtol=1e-8) for i in range(n)]
        a, b = X(0.), X(T/arm); lift = min(A.F(i, e + B.g[i].min()) for i in range(n))*arm*worms; kc = np.mean([T/arm/(y-x) for x, y in zip(a, b)])*ct**2; k = 1/(1/kc + 1/kb + 1/ka)
        out.append((e*1e3, 2000*max(A.peak(i, e/2+x) for i, x in enumerate(b))**.5, lift, u(kc), u(kb), u(ka), u(k), 2000/u(k)*np.pi/648000*.4e6))
    return c, out


if __name__ == "__main__":
    with ProcessPoolExecutor() as ex:
        for d, o in ex.map(evaluate, ("wheel 320", "wheel 280", "wheel 420"), (12., 12., 18.)): show(d, o)
        for c, o in ex.map(rough, [(n, w, k) for n, w in (("wheel 320", 1), ("wheel 280", 1), ("wheel 280", 2), ("wheel 420", 1)) for k in (1500., 700.)]):
            print(f"{c[0]}, worms {c[1]}, axial support {c[2]:.0f} N/um (assumed, at a = 200)")
            for q in o: print("   extra %4.0f um  p %5.0f MPa  other row lifts at %5.0f N m | contact %4.0f teeth %4.0f support %4.0f -> %4.0f N m/arcsec | %4.0f um" % q)
