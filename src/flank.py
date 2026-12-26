"""Consistent flank search. The worm raceway may be relieved only as a function of the position ON THE WORM,
q = th + z/(i rho(th)), and of depth; the tooth flank only as a function of (z, depth). gap(q,z,R) = T - H(z,R) + w(q,R),
w = -min_z(T-H): the worm is then the envelope of the tooth, never overlaps and always touches in every row."""
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RI
from capacity import Design, d0q0
from geometry import height, normal_factor
NR, NZ = 5, 61
def family(d, nq=61):
    """T on a (q, z, R) grid: normal height of the unrelieved groove met by tooth point (z,R) when worm strip q is there."""
    p = d.pair(); q = np.linspace(0. if d.split else -p.wrap, p.wrap, nq); zm = p.r1*np.sin(np.radians(d.half)); z = np.linspace(-zm, zm, NZ); R = np.linspace(-d.L/2, d.L/2, NR)*np.cos(p.pa)
    F = np.empty((nq, NZ, NR))
    for i, Q in enumerate(q):
        t = Q - z/(p.ratio*p.rho(Q))
        for _ in range(3): t = Q - z/(p.ratio*p.rho(t))
        rr = p.r1 - R[None]; arc = p.a - np.sqrt(rr**2 - z[:, None]**2) - p.r2; F[i] = height(p, arc, z[:, None], t[:, None])*normal_factor(p, t)[:, None]
    return p, q, z, R, F
def rollers(d, p, mirror=False, nphi=30, frac=0.):
    tp = 2*np.pi/d.z2; j = np.arange(-d.z2, d.z2+1); b = d.fill*d.D/p.r1; h = np.radians(d.half); kk = np.arange(-int(h/b)-2, int(h/b)+3); out = []
    for x in (np.arange(nphi)+frac)/nphi:
        t = (j+x)*tp; t = -t if mirror else t; t = t[np.abs(t) <= p.wrap + .03]; al = kk[None]*b + np.mod(p.ratio*t/2, b)[:, None]; T = np.broadcast_to(t[:, None], al.shape); zz = p.r1*np.sin(al)
        Q = T + zz/(p.ratio*p.rho(T)); ok = (np.abs(al) <= h) & (np.abs(Q) <= p.wrap) & (Q >= (0. if d.split else -9.)); out.append((T[ok], Q[ok], zz[ok], al[ok]))
    return out
def basis(z, R, n=6):
    u, r = z/z[-1], R/R[-1]; return np.stack([u[:, None]**k*np.ones(NR) for k in range(1, n+1)] + [u[:, None]**k*r[None] for k in range(1, n+1)] + [np.ones((len(z), 1))*r[None]], 0)
def search(c, budget=40., nphi=30, lim=.35):
    d, seed = c; p, q, z, R, F = family(d); B = basis(z, R); mid = F[len(q)//2]; dref, Q0 = d0q0(d); ex = 1.5 if d.kind == 'ball' else 10/9; k = Q0/dref**ex/NR; ro = rollers(d, p, nphi=nphi); f = RI((q, z), F)
    pre = [(f(np.stack([Q, zz], -1)), np.clip(np.searchsorted(z, zz)-1, 0, NZ-2), np.clip(np.searchsorted(q, Q)-1, 0, len(q)-2), zz, Q) for _, Q, zz, _ in ro]
    pre = [(T, iz, (zz-z[iz])/(z[1]-z[0]), iq, (Q-q[iq])/(q[1]-q[0])) for T, iz, iq, zz, Q in pre]
    def loads(H, dl=dref):
        w = -(F-H).min(1); L = []
        for T, iz, a, iq, b in pre:
            g = T - (H[iz]*(1-a)[:, None] + H[iz+1]*a[:, None]) + w[iq]*(1-b)[:, None] + w[iq+1]*b[:, None]; L.append((k*np.clip(g.min()+dl-g, 0, None)**ex).sum() if len(g) else 0.)
        return np.array(L)
    def score(x):                                              # relief beyond lim (mm) would thin the thread: penalised
        H = mid + np.tensordot(x, B, 1); L = loads(H); r = np.ptp((F-H).min(1)); return -(L.min() + .3*L.mean())*max(1 - 3*max(r/lim-1, 0), .05)
    rng = np.random.default_rng(seed); fit = lambda H: np.linalg.lstsq(B.reshape(len(B), -1).T, (H-mid).ravel(), rcond=None)[0]
    starts = [fit(F.min(0)), np.zeros(len(B)), fit(F[:len(q)//2+1].min(0)), fit(F[len(q)//2:].min(0))]; starts += [starts[0]*rng.uniform(.2, 1.) + rng.normal(0, .03, len(B)) for _ in range(6)]
    sc = [score(x) for x in starts]; order = np.argsort(sc); env = loads(F.min(0)); best = (min(sc), starts[order[0]]); t0 = time.time()
    for s in order[:3]:
        m, cur, C, sig, t1 = starts[s].copy(), sc[s], np.abs(F-mid).max()*np.r_[np.ones(6), .3*np.ones(7)], .1, time.time(); n = len(B)
        A = np.eye(n); ps = np.zeros(n)                          # (1+1)-CMA style with covariance learning
        while time.time() - t1 < budget/3:
            y = A@rng.normal(size=n); v = score(m + sig*C*y)
            if v < cur: cur = v; m = m + sig*C*y; sig *= 1.3; ps = .8*ps + .6*y; A = np.linalg.cholesky(.9*A@A.T + .1*np.outer(ps, ps) + 1e-9*np.eye(n))
            else: sig *= .93
            if sig < 1e-6: sig = .02; A = np.eye(n)
        if cur < best[0]: best = (cur, m)
    H = mid + np.tensordot(best[1], B, 1); L = loads(H); ct = np.cos(p.pa)*np.cos(np.arctan(p.r2/(p.ratio*p.r1)))*p.r2/1e3; w = -(F-H).min(1)
    return d, seed, env.min()*ct, L.min()*ct, L.mean()*ct, np.ptp(w)*1e3, best[1]
class Loop:
    """Gaps of one loop for a set of mesh phases, same interface as sizing.Loop; fld = (Pair, coefficients)."""
    def __init__(s, d, fld, mirror, nphi=60, ns=NR):
        p, q, z, R, F = family(d); H = F[len(q)//2] + np.tensordot(fld[1], basis(z, R), 1); w = -(F-H).min(1); s.d, s.p, s.nphi, s.ns = d, p, nphi, NR
        s.dref, s.Q = d0q0(d); s.ex = 1.5 if d.kind == "ball" else 10/9; s.k = s.Q/s.dref**s.ex/NR; f, h, wf = RI((q, z), F), RI((z,), H), RI((q,), w); s.g, s.T, s.A = [], [], []
        for T, Q, zz, al in rollers(d, p, mirror, nphi): s.g.append(f(np.stack([Q, zz], -1)) - h(zz[:, None]) + wf(Q[:, None])); s.T.append(np.clip(T, -p.wrap, p.wrap)); s.A.append(al)
    def q(s, i, x): return s.k*np.clip(x - s.g[i], 0, None)**s.ex
    def F(s, i, x): return s.q(i, x).sum()
    def cap(s):
        ct = np.cos(s.p.pa)*np.cos(np.arctan(s.p.r2/(s.p.ratio*s.p.r1)))*s.p.r2/1e3; L = np.array([s.F(i, g.min()+s.dref) for i, g in enumerate(s.g)])
        n = np.mean([(s.q(i, g.min()+s.dref).sum(1) > .05*s.Q).sum() for i, g in enumerate(s.g)]); return L.min()*ct, L.mean()*ct, n
    def peak(s, i, x): return s.q(i, x).max()*NR/s.Q


BM = 1.1*.83                                                   # ISO 281: material factor, edge factor


def damage(s, X, nt=24, na=16):
    """ln(1/S)/ln(1/.9) coefficients (worm, wheel) for ONE wheel revolution; grows with revs^(9/8). Lundberg-Palmgren
    line contact: a raceway patch of track length l rolled over N times by load Q survives with 90 % if
    Q = 552 bm lam D^(35/27) L^(7/9) (l/pi)^(-2/9) (N/0.5e6)^(-1/4)   (N, mm)."""
    p, d = s.p, s.d; tp = 2*np.pi/d.z2; h = np.radians(d.half); W, G = np.zeros((nt, s.ns)), np.zeros((na, s.ns)); dth = tp/s.nphi
    for i, x in enumerate(X):
        q = s.q(i, x)*s.ns; iw = np.clip(((s.T[i]+p.wrap)/(2*p.wrap)*nt).astype(int), 0, nt-1); ia = np.clip(((s.A[i]+h)/(2*h)*na).astype(int), 0, na-1)
        rol = p.ratio*p.rho(s.T[i])*dth/2; np.add.at(W, iw, q**4*rol[:, None]); np.add.at(G, ia, q**4*rol[:, None])
    c = p.wrap*2*(np.arange(nt)+.5)/nt - p.wrap; lw = p.ratio*p.rho(c)*2*p.wrap/nt; lg = np.full(na, p.r1*2*h/na); W, G = W/lw[:, None], G/lg[:, None]
    K = 552*BM*d.D**(35/27)*d.L**(7/9); dam = lambda M, l, n: ((M*n/K**4/.5e6)**(9/8)*(l/np.pi)[:, None]/s.ns).sum()
    return dam(W, lw, p.ratio)*d.z1, dam(G, lg, 1.)*d.z2


Loop.damage = damage
