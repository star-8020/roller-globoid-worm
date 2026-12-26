"""Both loops on ONE shaft, no bearing in the adjustment. Which loads on the worm do the roller loops carry, and what is left for the housing?
Forces are those of the wheel teeth on the worm through the rollers, about the throat centre (0,a,0). x worm axis, y away from the wheel, z wheel axis.
'slide1': worm in two halves on one shaft, half B moved p toward the throat by shim or nut, half A stays."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import RegularGridInterpolator
from kin import *
from fewparts import Drive

def arms(L, g, mirror, half=20., Dw=3., nph=48):
    """Line of action of every roller slice: unit force on the worm and its moment arm (6 x phases x rollers x slices)."""
    R, z, th = L.R, L.z, L.th; ZZ = np.broadcast_to(z[:, None], (len(z), len(R))); RR = R[None] + (g.r1 - R[None]) - np.sqrt((g.r1 - R[None])**2 - ZZ**2); J = []
    for t in th:
        T = height(g, "none", 0, RR, ZZ, t, 0.); Tr = np.gradient(T, axis=1)/np.gradient(RR, axis=1); Tz = (np.gradient(T, axis=0) - Tr*np.gradient(RR, axis=0))/np.gradient(ZZ, axis=0)
        nf = 1/np.sqrt(1+Tr**2+Tz**2); s, c = np.sin(t), np.cos(t); er, et, ez = np.array([s, c, 0]), np.array([c, -s, 0]), np.array([0, 0, 1.])
        n = (et - Tr[..., None]*er - Tz[..., None]*ez)*nf[..., None]; P = (g.r2+RR)[..., None]*er + T[..., None]*et + ZZ[..., None]*ez - ax(g)
        if mirror: n = n*[-1, 1, 1]; P = P*[-1, 1, 1]
        J.append(np.concatenate([n, np.cross(P, n)], -1))
    it = RegularGridInterpolator((th, z, R), np.array(J)); beta = 1.03*Dw/g.r1; kk = np.arange(-int(np.radians(half)/beta)-2, int(np.radians(half)/beta)+3)
    out = np.zeros(L.v["w"].shape + (6,))
    for j, x in enumerate(np.linspace(0, 1, nph, endpoint=False)):
        t = (np.arange(-g.i, g.i+1) + x)*2*np.pi/g.i; t = -t if mirror else t; t = t[(t >= th[0]-1e-9) & (t <= th[-1]+1e-9)]
        al = kk[None]*beta + np.mod(g.i*t/2, beta)[:, None]; ok = np.abs(al) <= np.radians(half)
        tt = np.clip(np.broadcast_to(t[:, None], al.shape)[ok], th[0], th[-1]); zz = g.r1*np.sin(al[ok])
        if len(tt): out[j, :len(tt)] = it(np.stack(np.broadcast_arrays(tt[:, None], zz[:, None], R[None]), -1))
    return out

class D1(Drive):
    def gaps(s, kind, p, b, x, dy=0.):
        if kind != "slide1": return super().gaps(kind, p, b, x, dy)
        ga, gb = super().gaps("none", 0, b, x, dy); return ga, gb - p*s.B.v["slide"]

def job(c):
    name, kw, kind = c; D = D1(**kw); g = D.g; JA, JB = arms(D.A, g, False), arms(D.B, g, True); o = [name]
    if kind == "slide1":
        q = D.B.field["slide"]/D.B.field["w"]; m = q[:, 40, 3]; o.append(f"   20 um of shim closes {20*m.min():.1f}..{20*m.max():.1f} um along the half (throat plane), {20*q.min():.1f}..{20*q.max():.1f} over the whole flank")
        r = [D.report(kind, b) for b in (0., .01, .02, .05)]
        o += [f"   b={b:2d} um: shim {k['p']-r[0]['p']:.1f} um beyond the preload setting {r[0]['p']:.1f}, preload {k['pre'][0]:.2f}..{k['pre'][1]:.2f}, heaviest roller at work {k['peakW']:.2f}, stiffness {k['stiff']:.0f}" for b, k in zip((0, 10, 20, 50), r)]
    p = D.setting(kind, .02)
    for lab, F in (("preload only", 0.), ("work load +x", D.Fw), ("work load -x", -D.Fw)):
        x, qa, qb = D.balance(kind, p, .02, F); W = np.einsum("jkl,jklm->jm", qa, JA) + np.einsum("jkl,jklm->jm", qb, JB); f = W/D.Fw
        o.append(f"   {lab:13s} on the worm, in units of the work load {D.Fw:.0f} N: Fx {f[:,0].mean():+.2f}  Fy {f[:,1].mean():+.2f} ({f[:,1].min():+.2f}..{f[:,1].max():+.2f})  Fz {f[:,2].mean():+.2f}   moments/(Fw x 25 mm): x {f[:,3].mean()/25:+.2f} y {f[:,4].mean()/25:+.2f} z {f[:,5].mean()/25:+.2f} ({f[:,5].min()/25:+.2f}..{f[:,5].max()/25:+.2f})")
    x, ga, gb = None, *D.gaps(kind, p, .02, D.balance(kind, p, .02)[0]); k = lambda L, q: L.k*10/9*np.clip(-q, 0, None)**(1/9)*(q < 0)
    K = np.einsum("jkl,jklm,jkln->jmn", k(D.A, ga), JA, JA) + np.einsum("jkl,jklm,jkln->jmn", k(D.B, gb), JB, JB); K = K.mean(0); s = np.diag(K)/1e3
    o.append(f"   contact stiffness of the preloaded loops: x {s[0]:.0f}, y {s[1]:.0f}, z {s[2]:.0f} N/um; tilt about y {s[4]/1e3:.0f}, about z {s[5]/1e3:.0f} N m/mrad")
    down = min((JA[..., 1][np.any(JA != 0, -1)]).min(), (JB[..., 1][np.any(JB != 0, -1)]).min()); o.append(f"   smallest y component of any roller force: {down:+.3f} (negative would mean a roller can pull the worm toward the wheel)")
    return "\n".join(o)
if __name__ == "__main__":
    cs = []
    for i in (20, 40): cs += [(f"ratio {i}, undivided worm, larger rollers in loop B", dict(i=i), "over"), (f"ratio {i}, two halves on one shaft, shim", dict(i=i, halves=True), "slide1")]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(job, cs): print(r, flush=True)
