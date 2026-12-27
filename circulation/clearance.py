"""Separating-plane certificates for complete motion intervals, including the seam."""
import numpy as np
from scipy.spatial import cKDTree
from .model import N, dot, norm, unit


def separation(p, u, q, v, roller):
    """Positive = lower bound on Euclidean clearance, negative = inconclusive.
    No reliance on capsule ends or a center-distance-only collision test."""
    d = q-p
    t = unit(d)

    def projected(n):
        return (np.abs(dot(n, d))-roller.support(dot(n, u))-roller.support(dot(n, v)))

    a = t-u*dot(t, u)[..., None]
    b = t-v*dot(t, v)[..., None]
    c = np.cross(u, v)
    return np.maximum.reduce([projected(t), projected(unit(a)),
                              projected(unit(b)), projected(unit(c))]) - 1.e-8


def at_stations(rows, roller):
    result = {}
    for name, a in rows.items():
        p, u = a[:, :3], a[:, 3:]
        q, v = np.roll(p, -1, 0), np.roll(u, -1, 0)
        d = q-p
        # Prove penetration by an interior witness, never by a negative projection.
        def inside(x, axis):
            h = dot(x, axis)
            return ((norm(x-axis*h[:, None]) < roller.radius-1e-8)
                    & (np.abs(h) < roller.half-roller.chamfer-1e-8))
        hit = np.zeros(N, dtype=bool)
        for f in np.linspace(-.98,.98,113)*(roller.half-roller.chamfer):
            a0 = .5*(d+f*(u+v))
            z = .5*(d+u*dot(a0,u)[:,None]+v*dot(a0-d,v)[:,None])
            hit |= inside(z,u) & inside(z-d,v)
        free = separation(p,u,q,v,roller) > 0
        if np.any(hit & free):
            raise ArithmeticError("inconsistent tests")
        result[name] = dict(overlap=int(hit.sum()), clear=int(free.sum()),
                            unresolved=int((~(hit | free)).sum()))
    return result


def _tree(p, q, radius, same):
    if same:
        return cKDTree(p).query_pairs(radius, output_type="ndarray").T
    a = cKDTree(p).sparse_distance_matrix(cKDTree(q), radius, output_type="coo_matrix")
    return a.row, a.col


def certify(m, r, gap, other=None, depth=15):
    """Within-loop: all pairs over a slot. Between loops: arbitrary relative phase.
    A slab is accepted only if a fixed separating plane survives its motion budget.
    For center V and unit-axis rate W the body moves <= (V+R*W)*dt in Hausdorff
    distance: use the shortest rotation mapping one axis to the other. Pure spin
    is immaterial. Offsets at large distance are bounded by the sphere test.
    """
    same = other is None
    if same:
        # At slot 1 the set is identical up to a cyclic relabeling.
        x = np.arange(m.count)+.5
        half = .5
        a = b = m
        travel = 2*(m.path.vmax+r.bound*m.path.omega)/min(m.w)
        y = x
    else:
        # Full Cartesian product of independent paths, not just synchronized poses.
        half = .5
        a, b = m.path, other.path
        x = y = np.arange(N)+.5
        travel = a.vmax+b.vmax+r.bound*(a.omega+b.omega)
    i,j = _tree(a(x)[0], b(y)[0], 2*r.bound+gap+travel*half+1e-7, same)
    x, y = x[i], y[j]
    examined, sampled, lower = 0, np.inf, np.inf
    for level in range(depth+1):
        if len(x) == 0:
            break
        examined += len(x)
        if len(x) > 1500000:
            return dict(ok=False, reason="subdivision budget", tested=examined)
        d = separation(*a(x), *b(y), r)
        if not np.isfinite(d).all():
            raise ArithmeticError("invalid projection")
        k = int(d.argmin())
        sampled = min(sampled, float(d[k]))
        uncertain = d < gap+travel*half+1e-9
        if (~uncertain).any():
            lower = min(lower, float(d[~uncertain].min()-travel*half-1e-9))
        if not uncertain.any():
            break
        if d[k] <= gap or level == depth:
            return dict(ok=False, reason="unresolved projection or insufficient gap",
                        tested=examined, lower_at_mid_mm=float(d[k]), level=level,
                        parameters=[float(x[k]),float(y[k])])
        half *= .5
        # common increment in one circuit, independent increments between circuits
        x, y = x[uncertain], y[uncertain]
        if same:
            x, y = np.r_[x-half,x+half], np.r_[y-half,y+half]
        else:
            x = np.r_[x-half,x-half,x+half,x+half]
            y = np.r_[y-half,y+half,y-half,y+half]
    return dict(ok=True, tested=examined, level=level,
                minimum_required_mm=gap,
                sampled_projection_mm=None if np.isinf(sampled) else sampled,
                retained_cells_bound_mm=None if np.isinf(lower) else lower)
