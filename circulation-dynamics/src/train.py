"""Rollers of one circuit in time: N bodies on the known path, one-sided contact between neighbours, traction-limited drive
only where worm and wheel really squeeze a roller, wall friction, inertia, centrifugal, Coriolis and gravity force.
Each roller has two speeds: v along the path and W = surface speed of its spin.  Semi-implicit steps; friction implicit.
Units N, mm, tonne, s.  Worm frame."""
import numpy as np
from numba import njit
MASS = np.pi*4*11.8*7.81e-9                                   # tonne
KEYS = 'alpha c tu kn ku d0 b vc'.split()


def pack(c, torque):
    """arrays for the stepper: per place, and over (place, delta)"""
    i = int(np.where(c['torques'] == torque)[0][0]); P, u, n, t = c['P'], c['u'], c['n'], c['t']
    g = np.stack([np.unwrap(c['alpha'])]+[c[k] for k in KEYS[1:]], 1); d1 = np.gradient(c['d0'], c['s'][1])
    vec = np.concatenate([P, t, n, u], 1); return dict(L=float(c['L']), ds=float(c['s'][1]), g=np.c_[g, d1, c['idx'] < 139.36], vec=vec, N=np.ascontiguousarray(c['N'][i]).astype(np.float64), ue=c['ue'].astype(np.float64), uu=c['uu'].astype(np.float64), dl0=float(c['dl'][0]), ddl=float(c['dl'][1]-c['dl'][0]))


@njit(cache=True, fastmath=True)
def run(L, ds, g, vec, Ntab, ue, uu, dl0, ddl, s, v, W, psi0, prof, dt, nstep, par, warm, every, trace, evlog, evb):
    """prof: rows (time, worm speed rad/s), linear in between.  par: mu_t, mu_g, mu_e, mu_rr, creep, k, zeta, grav, cover, m (inertia), floor, mb (weight).
    Returns the accumulated numbers, see `measure`."""
    mt, mg, me, mr, creep, k, zeta, grav, cover, m, floor, mb = par; n = len(s); M = len(g); nd = Ntab.shape[1]; cd = 2*zeta*np.sqrt(k*m/2); psi = psi0
    F = np.zeros(n); acc = np.zeros(64); hist = np.zeros((4, 400)); reg = np.zeros((3, 60)); gapmap = np.zeros((750, 6)); bins = np.zeros((72, 3)); bins[:, 1] = 1e9; ip = 0; ns = 0; ne = 0; Fpk = np.zeros(n); Jimp = np.zeros(n); dv0 = np.zeros(n)
    A = np.empty((n, 10)); V = np.empty((n, 12)); D = np.empty(n); eng = np.zeros(n)
    for it in range(nstep):
        tm = it*dt
        while ip < len(prof)-2 and tm >= prof[ip+1, 0]: ip += 1
        a = (prof[ip+1, 1]-prof[ip, 1])/(prof[ip+1, 0]-prof[ip, 0]); om = prof[ip, 1]+a*(tm-prof[ip, 0]) if tm < prof[-1, 0] else prof[-1, 1]
        if tm >= prof[-1, 0]: a = 0.
        psi += om*dt; hot = tm >= warm
        cp, sp = np.cos(psi), np.sin(psi)
        for i in range(n):
            x = (s[i] % L)/ds; j = int(x); f = x-j; j = j % M; j1 = (j+1) % M
            for q in range(10): A[i, q] = g[j, q]*(1-f)+g[j1, q]*f
            if j1 == 0: A[i, 0] = g[j, 0]                       # the angle is unwrapped along the path
            for q in range(12): V[i, q] = vec[j, q]*(1-f)+vec[j1, q]*f
        for i in range(n):
            i1 = i+1 if i < n-1 else 0; sn = s[i1]+(L if i1 == 0 else 0.); x = A[i, 6]*(sn-s[i]-A[i, 5]); D[i] = x
            if x < 0:
                rate = A[i, 6]*(v[i1]-v[i]*(1+A[i, 8])); f0 = -k*x-cd*rate; F[i] = f0 if f0 > 0 else 0.
            else: F[i] = 0.
            if hot:
                if F[i] > 0:
                    if Jimp[i] == 0: dv0[i] = v[i]-v[i1]
                    Jimp[i] += F[i]*dt
                    if F[i] > Fpk[i]: Fpk[i] = F[i]
                elif Jimp[i] > 0:
                    if ne < len(evlog): evlog[ne, 0] = tm; evlog[ne, 1] = s[i] % L; evlog[ne, 2] = Fpk[i]; evlog[ne, 3] = Jimp[i]; evlog[ne, 4] = dv0[i]; ne += 1
                    Jimp[i] = 0.; Fpk[i] = 0.
        Pin = 0.; Pd = 0.; Pc = 0.; NL = 0; NT = 0.; Pl = 0.
        for i in range(n):
            ib = i-1 if i > 0 else n-1; Fb, Ff = F[ib], F[i]; c, tu, bi, d1 = A[i, 1], A[i, 2], A[i, 6], A[i, 8]; race = A[i, 9] > .5
            Px, Py, Pz = V[i, 0], V[i, 1], V[i, 2]
            # body force per mass in the worm frame: centrifugal, Coriolis, Euler, gravity (along the wheel axis z)
            vy, vz = v[i]*V[i, 4], v[i]*V[i, 5]; gx = 0.; gy = om*om*Py+2*om*vz+a*Pz-grav*sp; gz = om*om*Pz-2*om*vy-a*Py-grav*cp
            bt = gy*V[i, 4]+gz*V[i, 5]; bn = gy*V[i, 7]+gz*V[i, 8]; bu = gy*V[i, 10]+gz*V[i, 11]
            pc = .5*(Fb+Ff)*A[i, 5]+mb*v[i]*v[i]                  # pushed train and centripetal need, both times the curvature
            Rn = pc*A[i, 3]-mb*bn; Ru = pc*A[i, 4]-mb*bu; Rn = abs(Rn)+mr*abs(Fb-Ff); out = Ru < 0; Ru = abs(Ru)   # reaction inwards = pressed outwards
            N = 0.; e2 = 0.; u2 = 0.
            if race:
                dd = A[i, 0]+psi-np.pi; dd = (dd+np.pi) % (2*np.pi)-np.pi; y = (dd-dl0)/ddl
                if y >= 0 and y < nd-1:
                    q = int(y); fy = y-q; x = (s[i] % L)/ds; j = int(x); fx = x-j; j = j % M; j1 = (j+1) % M
                    N = (Ntab[j, q]*(1-fy)+Ntab[j, q+1]*fy)*(1-fx)+(Ntab[j1, q]*(1-fy)+Ntab[j1, q+1]*fy)*fx
                    if N > 0: e2 = om*(ue[j, q]*(1-fy)+ue[j, q+1]*fy); u2 = om*(uu[j, q]*(1-fy)+uu[j, q+1]*fy)
            s0 = floor+creep*abs(om)*27.
            a1, b1 = c*v[i]-W[i], tu*v[i]; z1 = np.sqrt(a1*a1+b1*b1)+1e-9; a2, b2 = c*v[i]+W[i]-e2, tu*v[i]-u2; z2 = np.sqrt(a2*a2+b2*b2)+1e-9
            Gw = (mt*N+mg*Rn)*np.tanh(z1/s0)/z1; Gh = mt*N*np.tanh(z2/s0)/z2 if N > 0 else 0.
            vc = A[i, 7]*om if (cover > 0 and race and out) else 0.
            r = v[i]-vc; z3 = abs(r)+1e-9; Ge = me*Ru*np.tanh(z3/s0)/z3
            wb, wf = W[ib], W[i+1 if i < n-1 else 0]; hb = abs(W[i]+wb)+1e-9; hf = abs(W[i]+wf)+1e-9; Gb = mr*Fb*np.tanh(hb/s0)/hb; Gf = mr*Ff*np.tanh(hf/s0)/hf
            Fe = Fb*A[ib, 6]-Ff*bi*(1+d1)+mb*bt
            a11 = m/dt+(Gw+Gh)*(c*c+tu*tu)+Ge; a12 = c*(Gh-Gw); a22 = .5*m/dt+Gw+Gh+Gb+Gf
            r1 = m/dt*v[i]+Fe+Gh*(c*e2+tu*u2)+Ge*vc; r2 = .5*m/dt*W[i]+Gh*e2-Gb*wb-Gf*wf; det = a11*a22-a12*a12
            v1 = (r1*a22-r2*a12)/det; W1 = (a11*r2-a12*r1)/det
            if N > 20: eng[i] = 1
            elif N == 0: eng[i] = 0
            if hot:
                vm, wm = v1, W1; q1, p1 = c*vm-wm, tu*vm; q2, p2 = c*vm+wm-e2, tu*vm-u2
                Pd += Gw*(q1*q1+p1*p1)+Gh*(q2*q2+p2*p2)+Ge*(vm-vc)**2+Gb*(wm+wb)*wm+Gf*(wm+wf)*wm
                Pd += Fb*A[ib, 6]*v[ib]*(1+A[ib, 8])-Ff*bi*0-Fb*A[ib, 6]*vm     # what the contact with the roller behind eats
                Pin -= Gh*(q2*e2+p2*u2); Pc -= Ge*(vm-vc)*vc
                if N > 20:
                    use = np.sqrt((Gw*q1)**2+(Gh*q2)**2)/(mt*N*1.41421356); sl = max(abs(q1), abs(q2))/(abs(om)*27.+1e-9); NL += 1; NT += N; Pl += Gw*q1*q1+Gh*q2*q2
                    acc[10] += 1; acc[11] += sl; acc[12] += use > .45; acc[13] = max(acc[13], sl); acc[14] += abs(c*vm-e2/2)/(abs(om)*27.+1e-9)
                    h = min(399, int(use*200)); hist[1, h] += 1; h = min(399, int(sl*1000)); hist[2, h] += 1
                acc[20] += Rn; acc[21] += Ru
                if Ru > acc[22]: acc[22] = Ru
            v[i] = v1; W[i] = W1
        for i in range(n): s[i] += v[i]*dt
        if s[0] >= L:
            for i in range(n): s[i] -= L
        elif s[0] < -L:
            for i in range(n): s[i] += L
        if hot:
            ns += 1; acc[0] += Pin; acc[1] += Pd; acc[2] += Pc; acc[3] += NL; acc[4] += NT; acc[5] += abs(om); acc[7] += Pl; acc[23] += om*0
            acc[6] += v.mean(); big = D.max(); acc[8] += big; acc[9] = max(acc[9], big)
            if NL == 0: acc[16] += 1
            h = int((psi/(2*np.pi) % 1)*72) % 72; bins[h, 0] += NT; bins[h, 2] += 1; bins[h, 1] = min(bins[h, 1], NT); hist[3, min(399, int(100*NT/evb[h]))] += 1
            fm = F.max(); acc[17] = max(acc[17], fm); acc[18] += fm; hist[0, min(399, int(fm))] += 1
            if it % 50 == 0:
                for i in range(n):
                    h = int(s[i] % L); gapmap[h, 0] += 1; gapmap[h, 1] += v[i]; gapmap[h, 2] += D[i]; gapmap[h, 3] += F[i]; gapmap[h, 4] = max(gapmap[h, 4], F[i]); gapmap[h, 5] = max(gapmap[h, 5], D[i])
        if every > 0 and it % every == 0:
            q = it//every
            if q < trace.shape[0]:
                trace[q, 0] = tm; trace[q, 1] = psi
                for i in range(n): trace[q, 2+i] = s[i]; trace[q, 2+n+i] = v[i]; trace[q, 2+2*n+i] = F[i]
    acc[30] = ns; acc[31] = psi; acc[32] = ne; return acc, hist, gapmap, bins


BASE = dict(mu_t=.05, mu_g=.1, mu_e=.1, mu_rr=.1, creep=.003, k=3e4, zeta=.215, grav=9810., cover=0., m=MASS, floor=.5, mb=MASS)


def place(c, n, how='even', seed=0):
    """starting places: 'even' = same share of play everywhere, 'heap' = all play in one gap, 'random'"""
    s, d0, L = c['s'], c['d0'], float(c['L']); f = lambda x: np.interp(x % L, np.r_[s, L], np.r_[d0, d0[:1]]); lo, hi = 0., 2.
    if how == 'even':
        def go(g):
            x = [0.]
            for _ in range(n): x.append(x[-1]+f(x[-1])+g)
            return x
        for _ in range(50): m = (lo+hi)/2; lo, hi = (m, hi) if go(m)[-1] < L else (lo, m)
        return np.array(go(lo)[:-1])
    x = [0.]; [x.append(x[-1]+f(x[-1])+1e-4) for _ in range(n-1)]; play = L-x[-1]-f(x[-1])
    if play < 0: raise ValueError('too many rollers')
    if how == 'heap': return np.array(x)
    r = np.random.default_rng(seed); w = r.random(n)**3; w *= play*.95/w.sum(); x = [0.]
    for i in range(n-1): x.append(x[-1]+f(x[-1])+w[i])
    return np.array(x)


def play(c, n):
    x = place(c, n, 'heap'); return float(c['L']-x[-1]-np.interp(x[-1], c['s'], c['d0']))


def simulate(c, n, rpm=660., torque=765., turns=12., warm=4., ramp=1., dt=1e-6, how='even', prof=None, every=0, log=400000, seed=0, **kw):
    q = pack(c, torque); p = BASE | kw; om = rpm*np.pi/30; T = 60/abs(rpm)
    if prof is None: prof = np.array([[0, 0], [ramp*T, om]]); tend = (turns+ramp/2)*T; w = (warm+ramp/2)*T
    else: prof = np.array(prof, float); tend = turns; w = warm
    ns = int(tend/dt); s = place(c, n, how, seed); v = np.zeros(n); W = np.zeros(n); tr = np.zeros((ns//every+1 if every else 1, 2+3*n)); ev = np.zeros((log, 5))
    acc, hist, gm, bins = run(q['L'], q['ds'], q['g'], q['vec'], q['N'], q['ue'], q['uu'], q['dl0'], q['ddl'], s, v, W, 0., prof, dt, ns, np.array([p[k] for k in ('mu_t', 'mu_g', 'mu_e', 'mu_rr', 'creep', 'k', 'zeta', 'grav', 'cover', 'm', 'floor', 'mb')], float), w, every, tr, ev, even_bins(c, torque)[:, 0]+1.)
    return dict(acc=acc, hist=hist, gm=gm, bins=bins, ev=ev[:int(acc[32])], trace=tr, s=s, v=v, W=W, n=n, torque=torque, rpm=rpm)


def even_bins(c, torque, pitch=4.6):
    """normal force of a loop with rollers evenly every 4.6 mm: mean and smallest value for 72 worm angles"""
    q = pack(c, torque); S = np.arange(0, float(c['load']), .1); j = np.minimum((S/q['ds']).astype(int), len(q['g'])-1); out = np.zeros((72, 2)); k = int(round(pitch/.1))
    for b in range(72):
        v = []
        for f in (.1, .3, .5, .7, .9):
            d = (q['g'][j, 0]+(b+f)/36*np.pi) % (2*np.pi)-np.pi; y = (d-q['dl0'])/q['ddl']; ok = (y >= 0) & (y < q['N'].shape[1]-1); y = np.where(ok, y, 0).astype(int); N = np.where(ok, q['N'][j, y], 0); v += [N[o::k].sum() for o in range(k)]
        out[b] = np.mean(v), np.min(v)
    return out


def nominal(c, torque, pitch=4.6):
    """mean normal force of a loop with evenly 4.6 mm spaced rollers"""
    q = pack(c, torque); return q['N'][q['g'][:, 9] > .5].sum()*q['ds']*q['ddl']/(2*np.pi)/pitch


def pct(h, p, w=1.): c = np.cumsum(h)/max(h.sum(), 1); return (np.searchsorted(c, p)+.5)*w


def measure(r, c):
    a = r['acc']; ns = a[30]; om = a[5]/ns; q = lambda i: a[i]/max(a[10], 1); vf = c['vf'][c['idx'] < 139.36][:, 360].mean()
    e = r['ev']; hits = e[e[:, 4] > 1.] if len(e) else e
    B, E = r['bins'], even_bins(c, r['torque']); B = B[B[:, 2] > 0]
    return dict(n=r['n'], rpm=r['rpm'], torque=r['torque'], play=play(c, r['n']), flow=a[6]/ns/om/vf*np.sign(r['rpm']), loaded=a[3]/ns, noload=a[16]/ns, force_min=B[:, 1].min()/max(E[:, 1].min(), 1e-9), low1=pct(r['hist'][3], .01, .01), low10=pct(r['hist'][3], .1, .01), force=a[4]/ns/max(nominal(c, r['torque']), 1e-9), slip_pct=100*q(11), dev_pct=100*q(14), use45=q(12), slip99=.1*pct(r['hist'][2], .99),
                drag=a[1]/ns/abs(om)/1e3, push=(a[0]+a[2])/ns/om/1e3, cover=a[2]/ns/om/1e3, drag_load=a[7]/ns/om/1e3, rest=(a[0]+a[2]-a[1])/a[1], Fmean=a[18]/ns, F99=pct(r['hist'][0], .99), Fmax=a[17], gapmean=a[8]/ns, gapmax=a[9], lip=a[21]/ns/r['n'], lipmax=a[22], hit99=np.percentile(hits[:, 4], 99) if len(hits) else 0, hitmax=hits[:, 4].max() if len(hits) else 0, Fhit=e[:, 2].max() if len(e) else 0)


def load(f): return dict(np.load(f))
def show(d): print(' '.join('%s=%.4g' % kv for kv in d.items()), flush=True)
