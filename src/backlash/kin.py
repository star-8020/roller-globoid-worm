"""Backlash take-up by moving ONE raceway loop of an hourglass worm. Written fresh for this study.

World frame (same as ../model): wheel axis = z through the origin, worm axis parallel to x through (0,a,0).
Groove mid-surface: swept by a straight roller axis lying in the wheel mid-plane, fixed to the wheel, pressure angle pa.
Two independent evaluations:
  linear()  first order: normal component of the displacement at each mid-plane contact, divided by that of a unit wheel turn
  finite()  no linearisation of the worm: displaced surface re-solved on a 3-D grid of the wheel flank (depth x face width),
            compared with the flank enveloped by the undisplaced worm
Both return the closing measured at the wheel pitch line, in mm, for a set of worm angles."""
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class G:
    a: float = 100.; r1: float = 25.; i: int = 20; lo: float = -20.; hi: float = 20.; pa: float = 0.
    @property
    def r2(s): return s.a - s.r1

XB = 60.                  # distance of the adjustable bushing from the throat, mm

def rotx(A, X):
    c, s = np.cos(A), np.sin(A); y, z = X[..., 1], X[..., 2]
    return np.stack([X[..., 0], c*y - s*z, s*y + c*z], -1)
def rotz(A, X):
    c, s = np.cos(A), np.sin(A); x, y = X[..., 0], X[..., 1]
    return np.stack([c*x - s*y, s*x + c*y, X[..., 2]], -1)
def ax(g): return np.array([0., g.a, 0.])

# ---- how the adjustable loop is moved. X world position, phi worm angle, d adjustment angle (rad). d>0 closes.
def move(g, mode, X, phi, d, e=(0., 0.)):
    W = ax(g)
    if mode == "none":   return X
    if mode == "cradle": return rotz(d, X)                              # own spin axis carried round the wheel axis
    if mode == "cradle_off":                                            # same, pivot misplaced by e
        E = np.array([e[0], e[1], 0.]); return E + rotz(d, X - E)
    if mode == "onshaft":                                               # tilted once, clamped to the common shaft
        B = rotx(-phi, X - W) + W                                       # to the worm body
        return W + rotx(phi, rotz(d, B) - W)
    if mode == "axial":  return X + np.array([-d*g.r2, 0, 0])           # slid along the worm axis
    if mode == "phase":  return W + rotx(-g.i*d, X - W)                 # turned about the worm axis (other method)
    if mode == "radial": return X + np.array([0, d*g.r2, 0])            # centre-distance error
    if mode == "clamp":                                                 # half worm piloted at the throat; its bushing at x = XB is moved by (-e0, +e1) mm
        return W + rotz(e[1]/XB, X - W) + np.array([-e[0], 0, 0])
    raise ValueError(mode)

def line(g, tp, y):
    """Point of the roller axis at wheel angle tp, distance y from the pitch point."""
    er = np.stack([np.sin(tp), np.cos(tp), 0*tp], -1); et = np.stack([np.cos(tp), -np.sin(tp), 0*tp], -1)
    y = np.asarray(y)[..., None]
    return g.r2*er + y*(np.cos(g.pa)*er + np.sin(g.pa)*et)

def surf(g, tp, y, t):
    """World position, at wheel angle t, of the groove point made when the wheel stood at tp."""
    return ax(g) + rotx(-g.i*(t - tp), line(g, tp, y) - ax(g))
# wheel turns clockwise (+x at the top) by t; worm turns by -i*t about x (hand of thread chosen that way)

def wheel_coords(g, X, t):
    s, c = np.sin(t), np.cos(t)
    return X[..., 0]*s + X[..., 1]*c - g.r2, X[..., 0]*c - X[..., 1]*s, X[..., 2]

def teeth(g, x):
    tp = 2*np.pi/g.i; t = (np.arange(-g.i, g.i+1) + x)*tp
    lo, hi = np.radians([g.lo, g.hi]); return t[(t >= lo-1e-12) & (t <= hi+1e-12)]

def linear(g, mode, d, xs, e=(0., 0.), per_tooth=False):
    out = []
    for x in xs:
        t = teeth(g, x); 
        if not len(t): out.append([np.nan] if per_tooth else np.nan); continue
        P = line(g, t, 0*t); h = 1e-6
        tp_ = (surf(g, t+h, 0*t, t) - surf(g, t-h, 0*t, t))/(2*h); y_ = (surf(g, t, 0*t+h, t) - surf(g, t, 0*t-h, t))/(2*h)
        n = np.cross(tp_, y_); n /= np.linalg.norm(n, axis=-1, keepdims=True)
        w = np.stack([P[:, 1], -P[:, 0], 0*t], -1)/g.r2                  # wheel turned by 1 mm at pitch line
        u = move(g, mode, P, -g.i*x*2*np.pi/g.i, d, e) - P
        c = -(n*u).sum(1)/(n*w).sum(1)
        out.append(c if per_tooth else c.max())
    return out if per_tooth else np.array(out)

def height(g, mode, d, R, z, t, phi, e=(0., 0.)):
    y = R/np.cos(g.pa); tp = t + 0*z
    f = lambda q, w: wheel_coords(g, move(g, mode, surf(g, q, w, t), phi, d, e), t)
    h1, h2 = 1e-6, 1e-4
    # start: groove point with the right z
    rho = g.a - g.r2*np.cos(t); tp = tp - np.arcsin(np.clip(z/rho, -.9, .9))/g.i
    r0, _, z0 = f(tp, y)
    if np.abs(z0 - z).max() > 2: tp = 2*t - tp
    for _ in range(25):
        r0, _, z0 = f(tp, y); ra, _, za = f(tp+h1, y); rb, _, zb = f(tp, y+h2)
        A, B, C, D = (ra-r0)/h1, (rb-r0)/h2, (za-z0)/h1, (zb-z0)/h2; k = A*D - B*C
        e1, e2 = R-r0, z-z0; tp = tp + (e1*D - e2*B)/k; y = y + (A*e2 - C*e1)/k
    r0, T, z0 = f(tp, y); assert np.abs(r0-R).max() + np.abs(z0-z).max() < 1e-8
    return T

def finite(g, mode, d, xs, L=3., half=20., nz=61, nR=5, ne=161, e=(0., 0.)):
    z = g.r1*np.sin(np.radians(np.linspace(-half, half, nz))); R = np.linspace(-L/2, L/2, nR)*np.cos(g.pa)
    RR = R[None] + (g.r1 - np.sqrt(g.r1**2 - z**2))[:, None]*1.0         # rows follow the groove depth
    ZZ = np.broadcast_to(z[:, None], RR.shape)
    # flank = envelope of the undisplaced worm (approached from the +T side: worm surface above the flank)
    H = np.min([height(g, "none", 0, RR, ZZ, t, 0.) for t in np.radians(np.linspace(g.lo, g.hi, ne))], 0)
    out, gap = [], []
    for x in xs:
        phi = -2*np.pi*x; v = []; q = []
        for t in teeth(g, x):
            # tooth t sits at worm angle -i*t = phi mod 2pi, so one phi serves all teeth
            q.append((height(g, mode, d, RR, ZZ, t, phi, e) - H)/(g.r2 + RR)*g.r2)
        q = np.array(q); out.append(-q.min() if len(q) else np.nan); gap.append(q)
    return np.array(out), gap, z
