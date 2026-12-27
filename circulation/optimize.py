"""Two-stage path/axis search and constrained phase-density optimization."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack, hstack, eye
from .model import LOAD, N, Path3D, Motion, norm, dot, unit
from .guide import fit
from .clearance import separation, certify


def integral_rows(left, right):
    """Exact integrals of periodic linear hat functions over short arcs."""
    j = np.floor(left).astype(int)
    if np.any(right-left > 2):
        raise ValueError("spacing interval too large")
    i = j[:,None]+np.arange(3)
    a = np.clip(left[:,None]-i,0,1)
    b = np.clip(right[:,None]-i,0,1)
    v = .5*(b*b-a*a)
    rows = np.broadcast_to(np.arange(len(j))[:,None], i.shape)
    return csr_matrix((np.r_[b-a-v,v].ravel(),
                       (np.r_[rows,rows].ravel(), np.r_[i,i+1].ravel()%N)),
                      shape=(len(j),N))


def spacings(path,r,gap,grid=8):
    # This local monotonicity heuristic is NOT used as the acceptance test.
    x = np.arange(N*grid)/grid
    p,u = path(x)
    def clearance(h):
        return separation(p,u,*path(x+h),r)
    lo,hi = np.zeros_like(x),np.full_like(x,1.98)
    if np.any(clearance(hi)<gap):
        raise ValueError("infeasible search range, increase center spacing or change path")
    for _ in range(16):
        mid = .5*(lo+hi)
        ok = clearance(mid)>=gap
        hi,lo = np.where(ok,mid,hi),np.where(ok,lo,mid)
    return x,hi


def density(path,r,gap,grid=8,count=None):
    """Integer closure, fixed load priority, bounded density gradient and curvature."""
    x,h = spacings(path,r,gap,grid)
    cap = integral_rows(x,x+h)
    diff = csr_matrix(np.roll(np.eye(N),1,axis=1)-np.eye(N))
    second = diff@diff
    A = vstack([cap,diff,-diff,second,-second],format="csr")
    b = np.r_[np.ones(len(x)),np.full(N*2,.060),np.full(N*2,.026)]
    locked = np.zeros(N)
    whole = int(LOAD)
    frac = LOAD-whole
    locked[:whole+1] = 1
    locked[[0,whole,whole+1]] = [.5, .5+frac-frac**2/2,frac**2/2]
    bounds = (.48,1.08)

    def lp(cost, **kw):
        res = linprog(cost,A_ub=A,b_ub=b,bounds=bounds,method="highs",**kw)
        if not res.success:
            raise ValueError("no feasible phase law: "+res.message)
        return res

    # Maximize load occupancy first. The second pass fixes integer roller count.
    top = lp(-locked)
    A = vstack((A,csr_matrix(-locked[None,:])),format="csr")
    b = np.r_[b,top.fun+.002]
    near = lp(-np.ones(N))
    n = int(np.floor(-near.fun+1e-7)) if count is None else count
    A,b = A[:-1],b[:-1]
    if n > -near.fun+1e-6:
        raise ValueError(f"requested {n} exceeds feasible near-optimum {-near.fun:.3f}")
    fixed = lp(-locked,A_eq=np.ones((1,N)),b_eq=[n])
    # Smooth excess variations without sacrificing more than .003 of a load slot.
    z = csr_matrix((A.shape[0],N))
    mat = vstack((hstack((A,z)),hstack((second,-eye(N))),hstack((-second,-eye(N))),
                  csr_matrix(np.r_[-locked,np.zeros(N)][None,:])),format="csr")
    smooth = linprog(np.r_[np.zeros(N),np.ones(N)], A_ub=mat,
                     b_ub=np.r_[b,np.zeros(2*N),fixed.fun+.003],
                     A_eq=np.r_[np.ones(N),np.zeros(N)][None,:], b_eq=[n],
                     bounds=[bounds]*N+[(0,None)]*N,method="highs")
    w = smooth.x[:N] if smooth.success else fixed.x
    w = w*(n/w.sum())
    return Motion(path,w), float(-near.fun)


def stats(m,r,grid=32):
    t = np.arange(N*grid)/grid
    p,u = m.path(t)
    v = m.path.s(t,1)[:,:3]
    q,b = m(m.phase(t)+1)
    g = separation(p,u,q,b,r)
    speed = norm(v)/np.interp(t,np.arange(N+1),np.r_[m.w,m.w[0]])
    k = int(g.argmin())
    return dict(count=m.count, mean_load_slots=float(m.phase(LOAD)),
                min_sample_bound_mm=float(g[k]), worst_index=float(t[k]),
                path_length_mm=float(np.mean(norm(v))*N),
                load_length_mm=float(np.mean(norm(v[:int(LOAD*grid)]))*LOAD),
                axial_skew_deg=float(np.degrees(np.arcsin(np.clip(abs(dot(unit(v),u)).max(),0,1)))),
                min_mm_per_slot=float(speed.min()),max_mm_per_slot=float(speed.max()),
                speed_ratio=float(speed.max()/speed.min()))


def search(data, r, gap, max_shift, max_tilt, planes, count=None):
    """Deterministic design space, shared density objective. Return a certified finalist."""
    trials, options = [], []
    for guard in (.012,.030,.065):
        for shift in sorted({0.,max_shift}):
            for tilt in sorted({0.,max_tilt}):
                row = dict(shift=shift,tilt=tilt,guard=guard)
                trials.append(row)
                path = Path3D(data,shift,tilt)
                try:
                    correction = fit(data, path, planes)
                    path = Path3D(data, shift, tilt, correction)
                    probe = np.arange(LOAD,N,1/32)
                    p0, u0 = Path3D(data)(probe)
                    p, u = path(probe)
                    row["peak_shift_mm"] = float(norm(p-p0).max())
                    row["peak_tilt_deg"] = float(np.degrees(np.arccos(
                        np.clip(dot(u,u0),-1.,1.))).max())
                    row["motion_budget_mm"] = float((norm(p-p0)+r.bound*norm(u-u0)).max())
                    if row["motion_budget_mm"] > .115:
                        raise ValueError("motion exceeds cached guide neighborhood")
                    m, relaxed = density(path,r,gap+guard,count=count)
                except ValueError as exc:
                    row['rejected'] = str(exc)
                    continue
                info = stats(m,r)
                row.update(info, relaxed_count=relaxed)
                if info["min_sample_bound_mm"] <= gap:
                    continue
                # Tie within a 0.05-slot bin, then favor count and lower axial skew.
                score = (round(info["mean_load_slots"]*20),m.count,
                         -info["axial_skew_deg"],-info["speed_ratio"],-shift,-tilt)
                options.append((score,m,row))
        for _,m,row in sorted(options,key=lambda t:t[0],reverse=True):
            cert = certify(m,r,gap)
            if cert['ok']:
                row['selected'] = True
                return m,cert,trials
            row['rejected'] = cert["reason"]
        options.clear()
    raise ValueError("No verified candidate. "+str(trials[-1]))
