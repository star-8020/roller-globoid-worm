"""Backlash take-up with the fewest parts. One-piece wheel, solid tapered teeth, cylindrical rollers along both flanks (user's sketch).
Everything here uses fixed teeth; self-contained apart from kin.py.

Flank A faces +x, worm on its +x side. Flank B is its mirror image (x -> -x), so B in mirrored axes is A again.
Normal gap of a roller slice = g0 + (b/2) w - p c -/+ x w
   g0 envelope gap (whole face width), w normal closing per mm of wheel motion at the pitch line, c normal closing per mm of the adjustment p
Adjustments p:  over    loop B gets rollers larger by p                          (no added part)
                radial  whole worm moved toward the wheel by p                    (no added part: housing shim)
                slide   worm in two halves, each moved p/2 toward the throat      (A on the +x half, B on the -x half)
                slideX  same with the flanks swapped (halves pushed apart)
                turn    exact reference: loop B carried round the wheel axis by p at the pitch line"""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import RegularGridInterpolator
from kin import G, height, teeth, wheel_coords

E1, NU = 206e3, .3
def roller(Dw, L, p0=2000.):
    Q = p0**2*np.pi*(Dw/2)/(E1/(2*(1-NU**2)))*L; return Q, 2*3.84e-5*Q**.9/L**.8     # approach over both contacts of the roller

class Loop:
    """One flank with its rollers for nph mesh phases, in its own (mirrored for B) axes."""
    def __init__(s, g, Dw, L, half=20., nph=48, mirror=False, nz=81, nR=7, nt=61):
        z = g.r1*np.sin(np.radians(np.linspace(-half, half, nz))); R = np.linspace(-L/2, L/2, nR)*np.cos(g.pa)
        ZZ = np.broadcast_to(z[:, None], (nz, nR)); RR = R[None] + (g.r1 - R[None]) - np.sqrt((g.r1 - R[None])**2 - ZZ**2)
        th = np.radians(np.linspace(g.lo, g.hi, nt)); h = .02; f = {k: [] for k in ("g0", "w", "over", "radial", "slide")}
        T = np.array([height(g, "none", 0, RR, ZZ, t, 0.) for t in th]); H = T.min(0)
        for k, t in enumerate(th):
            Tr = np.gradient(T[k], axis=1)/np.gradient(RR, axis=1); Tz = (np.gradient(T[k], axis=0) - Tr*np.gradient(RR, axis=0))/np.gradient(ZZ, axis=0)
            nf = 1/np.sqrt(1 + Tr**2 + Tz**2); f["g0"].append((T[k]-H)*nf); f["w"].append((g.r2+RR)/g.r2*nf); f["over"].append(1 + 0*nf)
            f["radial"].append((T[k] - height(g, "radial", -h/g.r2, RR, ZZ, t, 0.))*nf/h)
            f["slide"].append((T[k] - height(g, "axial", h/g.r2, RR, ZZ, t, 0.))*nf/h)
        s.field = {k: np.array(v) for k, v in f.items()}; s.th, s.R, s.z = th, R, z
        beta = 1.03*Dw/g.r1; kk = np.arange(-int(np.radians(half)/beta)-2, int(np.radians(half)/beta)+3); lst = []
        for x in np.linspace(0, 1, nph, endpoint=False):
            t = (np.arange(-g.i, g.i+1) + x)*2*np.pi/g.i; t = -t if mirror else t; t = t[(t >= th[0]-1e-9) & (t <= th[-1]+1e-9)]
            al = kk[None]*beta + np.mod(g.i*t/2, beta)[:, None]; ok = np.abs(al) <= np.radians(half)
            lst.append((np.clip(np.broadcast_to(t[:, None], al.shape)[ok], th[0], th[-1]), g.r1*np.sin(al[ok])))
        n = max(1, max(len(q[0]) for q in lst)); s.v = {}
        for k, F in s.field.items():
            it = RegularGridInterpolator((th, z, R), F); a = np.full((nph, n, nR), 1. if k == "g0" else 0.)
            for j, (t, zz) in enumerate(lst):
                if len(t): a[j, :len(t)] = it(np.stack(np.broadcast_arrays(t[:, None], zz[:, None], R[None]), -1))
            s.v[k] = a
        s.Q0, s.d0 = roller(Dw, L); s.k = s.Q0/s.d0**(10/9)/nR; s.nR = nR
    def q(s, gap): return s.k*np.clip(-gap, 0, None)**(10/9)

class Drive:
    def __init__(s, i=20, halves=False, wrap=20., pa=20., Dw=3., L=3., swap=False, r1=25., nph=48):
        lo, hi = (-wrap, wrap) if not halves else ((-wrap, 0.) if swap else (0., wrap))
        g = G(i=i, lo=lo, hi=hi, pa=-np.radians(pa), r1=r1); s.g = g
        s.A, s.B = Loop(g, Dw, L, nph=nph), Loop(g, Dw, L, nph=nph, mirror=True); s.swap = swap
        s.Fw = 2*wrap/360*i*s.A.Q0                                  # one fully loaded roller per engaged tooth
    def gaps(s, kind, p, b, x, dy=0.):
        a, c = s.A.v, s.B.v; x = np.reshape(x, (-1, 1, 1)); o = []
        for v, sg, me in ((a, 1, "A"), (c, -1, "B")):
            q = v["g0"] + b/2*v["w"] - sg*x*v["w"] - dy*v["radial"]
            if kind == "over": q = q - (p*v["over"] if me == "B" else 0)
            elif kind == "turn": q = q - (p*v["w"] if me == "B" else 0)
            elif kind == "radial": q = q - p*v["radial"]
            elif kind == "slide": q = q - p/2*v["slide"]
            o.append(q)
        return o
    def balance(s, kind, p, b, F=0., dy=0.):
        n = len(s.A.v["w"]); lo, hi = np.full(n, -.4), np.full(n, .4)
        for _ in range(44):
            x = (lo+hi)/2; ga, gb = s.gaps(kind, p, b, x, dy); d = s.A.q(ga).sum((1, 2)) - s.B.q(gb).sum((1, 2)) - F; lo = np.where(d < 0, x, lo); hi = np.where(d < 0, hi, x)
        ga, gb = s.gaps(kind, p, b, x, dy); return x, s.A.q(ga), s.B.q(gb)
    def setting(s, kind, b, share=.33):
        lo, hi = -.05, 1.
        for _ in range(36):
            p = (lo+hi)/2; f = s.balance(kind, p, b)[1].sum((1, 2)).mean()/s.Fw; lo, hi = (p, hi) if f < share else (lo, p)
        return p
    def report(s, kind, b, share=.33):
        p = s.setting(kind, b, share); x, qa, qb = s.balance(kind, p, b); f = qa.sum((1, 2))/s.Fw; nr, Q0 = s.A.nR, s.A.Q0
        xw, wa, wb = s.balance(kind, p, b, s.Fw)
        return dict(p=p*1e3, pre=(f.min(), f.max()), peak0=max(qa.max(), qb.max())*nr/Q0, te0=np.ptp(x)*1e3, peakW=wa.max()*nr/Q0, nW=(wa.sum(2) > .02*Q0).sum(1).mean(), teW=np.ptp(xw)*1e3, stiff=s.Fw/((xw-x).mean()*1e3))

def job(c):
    kw, kinds, bs = c; D = Drive(**kw); return kw, [(k, b, D.report(k, b)) for k in kinds for b in bs]
if __name__ == "__main__":
    B = (0., .005, .01, .02, .05); cs = []
    for i in (20, 40):
        cs += [(dict(i=i), ("over",), B), (dict(i=i), ("radial",), B), (dict(i=i, halves=True), ("turn", "slide"), B + (.2,)), (dict(i=i, halves=True, swap=True), ("slide",), (0., .02))]
    cs += [(dict(i=40, wrap=10.), ("over", "radial"), B)]
    print("b backlash removed (um) | setting p (um) | locked preload/Fw min..max | peak line load: preload only, at work | rollers loaded at work | position ripple um: idle, work | stiffness N/um")
    with ProcessPoolExecutor(4) as ex:
        for kw, r in ex.map(job, cs):
            print(kw)
            for k, b, o in r: print(f"   {k:7s} b={b*1e3:3.0f} p={o['p']:7.2f}  {o['pre'][0]:.2f}..{o['pre'][1]:.2f}  {o['peak0']:.2f} {o['peakW']:.2f}  {o['nW']:.1f}  {o['te0']:.1f} {o['teW']:.1f}  {o['stiff']:.0f}", flush=True)
