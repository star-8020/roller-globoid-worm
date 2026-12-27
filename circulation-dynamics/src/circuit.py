"""One roller circuit as numbers: path, contact distance between neighbours, and what worm + wheel do to a roller at
every place.  Units N, mm, t (tonne), s.  Everything a new tooth form changes is in this file.

Place on the path: arc length s (mm), worm frame.  delta: angle of the roller, seen from outside, away from the plane where
worm and wheel are closest.  The wheel tooth can touch a roller only for |delta| < `half`.
Tables over (s, delta): N normal force; ue, uu relative speed wheel - worm per rad/s of worm, across and along the roller axis.
"""
import sys, os
import numpy as np
from scipy.interpolate import CubicSpline, RegularGridInterpolator as RI
from scipy.optimize import brentq
SOLVER = os.environ.get('SOLVER', './rgw320'); MODEL = os.environ.get('MODEL', './step-320/src')
sys.path[:0] = [SOLVER, MODEL+'/model', MODEL+'/model/table']
A0, RAD, LEFF = 200., 2., 11.4           # centre distance, roller radius, cylindrical length
RATIO = 20.; WRAP = np.radians(15.); HALF = np.radians(28.); R2 = 148.
wrap = lambda x: (x+np.pi) % (2*np.pi) - np.pi


def path(loop='A1', ds=.2):
    """centre P, axis u (outwards), tangent t, flank normal n, rolling direction e = in the contact plane, across the axis"""
    from circulation.solve import restore
    m = restore(SOLVER+'/example')[loop]; x = np.linspace(0, 184, 184*64+1); p, u = m.path(x)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; L = s[-1]; n = int(round(L/ds)); g = np.arange(n)*L/n
    k = np.r_[True, np.diff(s) > 1e-9]; per = lambda y: CubicSpline(s[k], np.r_[y[:-1], y[:1]][k], bc_type='periodic'); fp, fu = per(p), per(u)
    P, U, T, K = fp(g), fu(g), fp(g, 1), fp(g, 2); U /= np.linalg.norm(U, axis=1)[:, None]; T /= np.linalg.norm(T, axis=1)[:, None]
    # curvature: light smoothing over 1 mm, the second derivative carries spline ripple
    w = np.hanning(13)[1:-1]; w /= w.sum(); K = np.stack([np.convolve(np.r_[c[-5:], c, c[:5]], w, 'valid') for c in K.T], 1)
    N = np.cross(U, T); N /= np.linalg.norm(N, axis=1)[:, None]; E = np.cross(N, U); idx = np.interp(g, s, x)
    return dict(L=L, s=g, P=P, u=U, t=T, K=K, n=N, e=E, idx=idx, fp=fp, fu=fu, load=np.interp(139.36, x, s), motion=m)


def segdist(p, u, q, v, h=LEFF/2):
    """distance of two axis segments, closest places on both"""
    d = p-q; b = (u*v).sum(-1); e = (d*u).sum(-1); f = (d*v).sum(-1); den = 1-b*b
    a = np.clip(np.where(den > 1e-12, (b*f-e)/np.where(den > 1e-12, den, 1), 0), -h, h)
    for _ in range(300): c = np.clip(b*a+f, -h, h); a = np.clip(b*c-e, -h, h)
    return np.linalg.norm(d+u*a[..., None]-v*c[..., None], axis=-1), a, c


def contact(c, gap=0.):
    """d0(s): how far ahead along the path the next roller sits when it touches; slope of the real gap there; place on the axis"""
    L, s, P, U = c['L'], c['s'], c['P'], c['u']; pose = lambda x: (c['fp'](x % L), (lambda y: y/np.linalg.norm(y, axis=-1)[..., None])(c['fu'](x % L)))
    lo, hi = np.full(len(s), 3.), np.full(len(s), 9.)
    # first place where they are clear for good: scan down from 9 mm, then bisect
    grid = np.arange(3., 9.01, .1); ok = np.array([segdist(P, U, *pose(s+g))[0] >= 2*RAD+gap for g in grid]); last = len(grid)-1-np.argmax(~ok[::-1], 0)
    lo, hi = grid[last], grid[np.minimum(last+1, len(grid)-1)]
    for _ in range(30): m = (lo+hi)/2; k = segdist(P, U, *pose(s+m))[0] >= 2*RAD+gap; hi = np.where(k, m, hi); lo = np.where(k, lo, m)
    d, a, _ = segdist(P, U, *pose(s+hi)); g2 = segdist(P, U, *pose(s+hi+.02))[0]; q, v = pose(s+hi)
    return hi, (g2-d)/.02, a, np.degrees(np.arccos(np.clip((U*v).sum(1), -1, 1)))


def gap_table():
    """gap of the unrelieved ('pure 20:1 motion') raceway to its own envelope: G(wheel angle, z, 5 places along the roller), mm"""
    from surf_min import T, NF, ZM, RM
    t = np.linspace(-WRAP-.03, WRAP+.03, 181); z = np.linspace(-ZM, ZM, 97); R = np.linspace(-RM, RM, 5)
    from geometry import height; from surf_min import p
    F = np.empty((len(t), len(z), 5)); rr = p.r1-R
    for i, a in enumerate(t): F[i] = height(p, p.a-np.sqrt(rr[None]**2-z[:, None]**2)-p.r2, z[:, None]*np.ones(5), np.full((len(z), 5), a))
    # strips that exist on the worm: |Q| <= wrap
    Q = t[:, None]+np.arcsin(z[None]/p.rho(t)[:, None])/RATIO; M = np.where((np.abs(Q) <= WRAP+1e-9)[:, :, None], F, np.inf); G = np.maximum(F-M.min(0)[None], 0)*NF(t)[:, None, None]     # 0 = touching; outside the worm ends no contact is counted anyway
    return t, z, G


def loads(c, torques=(0., 300., 765.), pre=.012, pitch=4.6, ends=0., from_deg=11.):
    """N(s, delta) for each wheel torque (positive = this loop carries it, negative = the opposite loops do)"""
    from capacity import d0q0; from surf_min import P as D, p
    t, z, G = gap_table(); f = RI((t, z), G, bounds_error=False, fill_value=9.); dref, Q0 = d0q0(D); ex = 10/9; k = Q0/dref**ex/5
    q1 = lambda T, zz, x: (k*np.clip(x[..., None]-f(np.stack([T, zz], -1)), 0, None)**ex).sum(-1)*(np.abs(zz) <= z[-1])
    away = lambda Q: ends*(lambda y: y*y*(3-2*y))(np.clip((np.abs(np.degrees(Q))-from_deg)/(15-from_deg), 0, 1))      # optional gentle run-out of the raceway ends, mm
    from surf_min import GAM; tp = np.radians(9.); nph = 72; ph = np.arange(nph)/nph; d = np.linspace(-HALF, HALF, 141); ct = np.cos(p.pa)*np.cos(np.arctan(p.r2/(p.ratio*p.r1)))*p.r2/1e3
    def F(phase, x):                                       # both starts, continuum of rollers
        T = (phase+np.arange(-4, 5))*tp; T = T[np.abs(T) <= WRAP+.03][:, None]*np.ones(len(d)); rho = p.rho(T); zz = -rho*np.sin(d); Q = T-d/RATIO
        return (q1(T, zz, x-away(Q))*(np.abs(Q) <= WRAP)*rho).sum()*(d[1]-d[0])/pitch
    phB = lambda a: (-a+2*GAM/tp) % 1.
    out = {}
    for sg in (1, -1):
        for M in torques:
            if M == 0 and sg < 0: continue
            X = np.array([brentq(lambda x: F(a, pre/2+x)-F(phB(a), pre/2-x)-sg*M/ct, -.15, .15, xtol=1e-7) for a in ph]); out[sg*M] = pre/2+X
    dl = np.linspace(-HALF*1.08, HALF*1.08, 721); S = c['s']; on = c['idx'] <= 139.36; Qs = np.arcsin(np.clip(c['P'][:, 0]/R2, -1, 1)); tab = {}
    T = Qs[:, None]+dl[None]/RATIO; rho = np.hypot(c['P'][:, 1], c['P'][:, 2])[:, None]; zz = -rho*np.sin(dl)
    for M, X in out.items():
        a = np.mod(T/tp, 1.); x = np.interp(a, np.r_[ph, 1.], np.r_[X, X[0]]); N = q1(T, zz, x-away(Qs)[:, None]); N[~on] = 0; tab[M] = N
    return dl, tab, out, ct


def speeds(c, dl):
    """wheel minus worm surface speed at the roller, per rad/s of worm; and the free-rolling speed along the path"""
    P, u, n, e, t = (c[k] for k in ('P', 'u', 'n', 'e', 't')); al = np.arctan2(P[:, 2], P[:, 1]); ue, uu = np.empty((2, len(P), len(dl))); spin = np.empty((len(P), len(dl)))
    for j, d in enumerate(dl):
        psi = np.pi+d-al; cc, ss = np.cos(psi), np.sin(psi); rot = lambda v: np.stack([v[:, 0], v[:, 1]*cc-v[:, 2]*ss, v[:, 1]*ss+v[:, 2]*cc], -1)
        W, E, Uw, Nn = rot(P), rot(e), rot(u), rot(n)
        # the wheel is on the side of the roller away from the raceway; +-2 mm changes the speed by under 0.3 %, side from the caller
        rel = lambda X: np.cross([0, 0, -1/RATIO], X-np.array([0, -A0, 0]))-np.cross([1., 0, 0], X)
        v = rel(W); ue[:, j] = (v*E).sum(1); uu[:, j] = (v*Uw).sum(1); spin[:, j] = ((rel(W+Uw*5)-rel(W-Uw*5))*E).sum(1)/10
    c_ = (t*e).sum(1); return ue, uu, spin, ue/2/c_[:, None]


def build(loop='A1', torques=(0., 300., 765.)):
    c = path(loop); d0, b, hc, fan = contact(c); dl, tab, X, ct = loads(c, torques); ue, uu, spin, vf = speeds(c, dl)
    q = lambda a, b_: (a*b_).sum(1)
    return dict(L=c['L'], s=c['s'], idx=c['idx'], P=c['P'], u=c['u'], n=c['n'], t=c['t'], e=c['e'], alpha=np.arctan2(c['P'][:, 2], c['P'][:, 1]), c=q(c['t'], c['e']), tu=q(c['t'], c['u']),
                kn=q(c['K'], c['n']), ku=q(c['K'], c['u']), d0=d0, b=b, hc=hc, fan=fan, load=c['load'], dl=dl, torques=np.array(list(tab)), N=np.array(list(tab.values())), X=np.array(list(X.values())), ct=ct, ue=ue, uu=uu, spin=spin, vf=vf.astype(np.float32), vc=-np.einsum('ij,ij->i', np.cross([1., 0, 0], c['P']), c['t']))


if __name__ == '__main__':
    r = build(); np.savez_compressed(sys.argv[1], **r); s, L = r['s'], r['L']; ds = s[1]
    print('loop length %.2f mm, load path %.2f' % (L, r['load'])); w = 1/r['d0']
    print('rollers touching all round: %.2f' % (w.sum()*ds)); print('d0 race min/max', r['d0'][r['idx'] < 139].min(), r['d0'][r['idx'] < 139].max())
    for M, N in zip(r['torques'], r['N']): print('torque', M, 'max N', N.max().round(0), 'arc loaded deg', np.degrees(((N > 5).sum(1)[r['idx'] < 139]).mean()*(r['dl'][1]-r['dl'][0])).round(1))
