"""User's method: the bushing of one half-worm is shifted slightly about the wheel axis while adjusting, then clamped to the housing.
Half-worms are piloted into each other at the throat (free to slide axially and tilt a little, carries torque).
Fixed tapered teeth, 3x3 mm rollers, both roller contacts counted."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from kin import *
from fewparts import Drive
A0 = 100.
def job(c):
    i, name, slope = c; D = Drive(i=i, halves=True); g = D.g; o = []                       # slope = radial / axial travel of the bushing; exact arc = XB/a
    from fewparts import Loop
    L = D.B; h = .02; R, z = L.R, L.z; ZZ = np.broadcast_to(z[:, None], (len(z), len(R))); RR = R[None] + (g.r1-R[None]) - np.sqrt((g.r1-R[None])**2 - ZZ**2)
    nf = L.field["over"]*0 + L.field["w"]*g.r2/(g.r2+RR); F = np.array([(height(g, "none", 0, RR, ZZ, t, 0.) - height(g, "clamp", 0., RR, ZZ, t, 0., e=(h, slope*h)))/h for t in L.th])*nf
    q = F/L.field["w"]; m = q[:, len(z)//2, len(R)//2]; k = 1/m.mean(); per = m*k*20; full = q*k*20
    # put the field on the rollers in place of 'slide'
    from scipy.interpolate import RegularGridInterpolator
    it = RegularGridInterpolator((L.th, z, R), F); v = np.zeros_like(L.v["w"]); beta = 1.03*3/g.r1; kk = np.arange(-7, 8)
    for j, x in enumerate(np.linspace(0, 1, len(v), endpoint=False)):
        t = -(np.arange(-g.i, g.i+1) + x)*2*np.pi/g.i; t = t[(t >= L.th[0]-1e-9) & (t <= L.th[-1]+1e-9)]; al = np.arange(-int(np.radians(20)/beta)-2, int(np.radians(20)/beta)+3)[None]*beta + np.mod(g.i*t/2, beta)[:, None]
        ok = np.abs(al) <= np.radians(20); tt = np.clip(np.broadcast_to(t[:, None], al.shape)[ok], L.th[0], L.th[-1])
        if len(tt): v[j, :len(tt)] = it(np.stack(np.broadcast_arrays(tt[:, None], g.r1*np.sin(al[ok])[:, None], R[None]), -1))
    L.v["over"] = v
    r = D.report("over", .02); r5 = D.report("over", .05)
    return f"ratio {i}, {name:34s}: axial travel for 20 um {k*20:.1f} um; closes {per.min():.1f}..{per.max():.1f} (mid face), {full.min():.1f}..{full.max():.1f} (whole flank); preload {r['pre'][0]:.2f}..{r['pre'][1]:.2f}, heaviest roller at work {r['peakW']:.2f}; at 50 um {r5['pre'][0]:.2f}..{r5['pre'][1]:.2f}, {r5['peakW']:.2f}"

def neck(ro=18., ri=9.):
    """Thin annular web machined into a one-piece worm at the throat: clamped-guided plate, axial travel and rotating tilt."""
    E, nu, out = 206e3, .3, []
    for t in (.5, .8, 1.2):
        K = E*t**3/12/(1-nu**2); f = [lambda r: 1+0*r, lambda r: r**2, np.log, lambda r: r**2*np.log(r)]; f1 = [lambda r: 0*r, lambda r: 2*r, lambda r: 1/r, lambda r: 2*r*np.log(r)+r]; f2 = [lambda r: 0*r, lambda r: 2+0*r, lambda r: -1/r**2, lambda r: 2*np.log(r)+3]
        r = np.linspace(ri, ro, 200); C = np.linalg.solve(np.array([[q(ro) for q in f], [q(ro) for q in f1], [q(ri) for q in f], [q(ri) for q in f1]], float), [0, 0, .044, 0])     # 27 um backlash part + 17 um preload part
        P = abs(2*np.pi*K*4*C[3]); s0 = 6*K*np.abs(sum(c*(b(r)+nu*a(r)/r) for c, a, b in zip(C, f1, f2))).max()/t**2
        g = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*np.log(r)]; g1 = [lambda r: 1+0*r, lambda r: -1/r**2, lambda r: 3*r**2, lambda r: np.log(r)+1]; g2 = [lambda r: 0*r, lambda r: 2/r**3, lambda r: 6*r, lambda r: 1/r]; th = .044/A0
        C = np.linalg.solve(np.array([[q(ro) for q in g], [q(ro) for q in g1], [q(ri) for q in g], [q(ri) for q in g1]], float), [0, 0, th*ri, th])
        s1 = 6*K*np.abs(sum(c*(b(r)+nu*(a(r)/r-w(r)/r**2)) for c, w, a, b in zip(C, g, g1, g2))).max()/t**2
        out.append(f"   web {t} mm: axial force {P:.0f} N for 44 um, bending stress {s0:.0f} MPa steady, +-{s1:.0f} MPa every turn, shear from 5.5 N m {5500/(2*np.pi*ri**2*t):.0f} MPa")
    k = E*np.pi*8**2/5/1e3; return f"one-piece worm: plain neck d16 x 5 mm is {k:.0f} N/um axially, 27 um would need {27*k/1e3:.0f} kN\n" + "\n".join(out)

if __name__ == "__main__":
    s0 = XB/A0; cs = [(i, n, s) for i in (20, 40) for n, s in (("arc or straight seat sloped 31 deg", s0), ("straight seat along the worm axis", 0.), ("slots, bushing 20 um too high", s0+.75), ("slots, bushing 20 um too low", s0-.75))]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(job, cs): print(r, flush=True)
    print(neck())
    r1, r2 = 25., 75.
    for i, Fw in ((20, 1110.), (40, 2220.)):
        Fmax, pre = 1.1*Fw, .33*Fw; print(f"ratio {i}: clamp must hold {Fmax:.0f} N along the worm; friction 0.12, safety 2 -> bolt force {2*Fmax/.12/1e3:.0f} kN; push force that sets the preload {pre:.0f} N; worm drag at preload with thrust-face friction 0.1 / 0.05: {(.1*20+.1)*2*pre/1e3:.2f} / {(.05*20+.1)*2*pre/1e3:.2f} N m; "
              f"torque on a half {pre*r2/i/1e3:.2f} N m against its own thrust friction {.1*20*pre/1e3:.2f} at 0.1 -> joint keeps to one side: {r2/i > .1*20+.1}")
    print("bushing radial clearance c: once the work load flips one bushing the shaft tilts c/120 mm; at the pitch line 25 c/120 = %.1f um for c = 30 um" % (30*25/120))
