"""RGW320 kinematics. Distances in mm. The path parameter x is an unwrapped STEP index."""
from dataclasses import dataclass
from pathlib import Path
import csv

import numpy as np
from scipy.interpolate import CubicSpline

DATA = Path(__file__).parent / "data" / "rgw320.csv"
NAMES = ("A1", "A2", "B1", "B2")
N = 184
# Lock through the nominal +15 deg endpoint (station ~139.36).
LOAD = 139.5
TURNS = ((140, 154), (170, 184))


def norm(a):
    return np.linalg.norm(a, axis=-1)


def unit(a):
    return a / np.maximum(norm(a)[..., None], 1e-14)


def dot(a, b):
    return np.sum(a * b, axis=-1)


@dataclass(frozen=True)
class Roller:
    radius: float = 2.0
    half: float = 5.9
    chamfer: float = 0.2

    def __post_init__(self):
        if not (np.isfinite([self.radius, self.half, self.chamfer]).all()
                and 0 <= self.chamfer < min(self.radius, self.half)):
            raise ValueError("invalid roller dimensions")

    @property
    def bound(self):
        return np.hypot(self.radius, self.half)

    def support(self, z):
        """Support of the solid in a unit direction with axis cosine z."""
        z = np.minimum(1., np.abs(z))
        r = np.sqrt(np.maximum(0., 1.-z*z))
        return self.half*z + self.radius*r - self.chamfer*np.minimum(z, r)


def read_rows(filename=DATA):
    rows = {k: [] for k in NAMES}
    with open(filename, encoding="utf-8-sig", newline="") as f:
        for a in csv.DictReader(f):
            r = rows[a["loop"]]
            if int(a["index"]) != len(r):
                raise ValueError("expected zero-based, ordered stations")
            r.append([float(a[i]) for i in "x y z ux uy uz".split()])
    for k in rows:
        a = np.asarray(rows[k])
        if (a.shape != (N, 6) or not np.isfinite(a).all()
                or np.max(np.abs(norm(a[:, 3:])-1)) > 1e-7
                or np.min(dot(a[:, 3:], np.roll(a[:, 3:], 1, axis=0))) < .90
                or np.max(np.abs(norm(a[:, :3]-np.roll(a[:, :3], 1, axis=0))-4.05)) > .25):
            raise ValueError(f"{k}: invalid RGW320 stations or axis orientation")
        rows[k] = a
    return rows


class Path3D:
    """Periodic cubic, with compact C2 corrections restricted to the two turns."""

    def __init__(self, data, shift=0., tilt=0., correction=None):
        self.shift, self.tilt = float(shift), float(tilt)
        x = np.arange(N+1)
        s = CubicSpline(x, np.vstack([data, data[0]]), bc_type="periodic")
        # Compact cubic B-splines: coefficients with zero support on locked spans.
        # Four boundary controls are zero. The constant term uses [1,4,1]/6.
        for a, b in TURNS:
            j = np.arange(a+2, b-1)
            p = data[:, :3]
            acc = p[j-1]+p[j+1]-2*p[j]
            tangent = unit(s(j, 1)[:, :3])
            axis = data[j, 3:]
            skew = dot(tangent, axis)
            normal = unit(tangent-axis*skew[:, None])
            alpha = -np.sign(skew)*np.minimum(np.abs(np.arcsin(np.clip(skew,-1,1))),
                                               np.radians(tilt))
            du = axis*(np.cos(alpha)-1)[:, None]+normal*np.sin(alpha)[:, None]
            c = np.zeros((N+3, 6))
            c[j+1, :3] = shift*acc/np.maximum(.6, norm(acc)[:, None])
            c[j+1, 3:] = du
            l, m, r, t = (c[a+k:b+k] for k in range(4))
            s.c[:, a:b] += np.stack([(-l+3*m-3*r+t)/6, (l-2*m+r)/2,
                                     (r-l)/2, (l+4*m+r)/6])
        self.correction = correction
        step = 1.
        if correction is not None:
            from .guide import basis
            step = .0625
            xx = np.arange(N*16+1)*step
            y = s(xx)
            y[:,:3] += basis(xx)@correction
            # The sum is a periodic C2 cubic on the sixteenth-index knot vector.
            s = CubicSpline(xx,y,bc_type='periodic')
        self.s = s
        # Derivative bound from the convex hull of quadratic Bernstein controls.
        A, B, C, D = s.c
        controls = np.stack((C, C+B*step, C+2*B*step+3*A*step**2))
        self.vmax = norm(controls[..., :3]).max()
        self.umax = norm(controls[..., 3:]).max()
        umin = norm(s(s.x[:-1]+step*.5)[:, 3:]).min() - .5*step*self.umax
        if umin < .5 or not np.isfinite(umin):
            raise ValueError("ill-conditioned axis normalization")
        self.omega = self.umax / umin

    def __call__(self, x):
        y = self.s(x)
        return y[..., :3], unit(y[..., 3:])

    def speed(self, x):
        return norm(self.s(x, 1)[..., :3])


class Motion:
    """Piecewise linear phase density w=d(slot)/dx. One slot moves every roller
    to the following position. Reverse by changing the sign of phase."""
    def __init__(self, path, w):
        self.path, self.w = path, np.asarray(w, float)
        if self.w.shape != (N,) or not np.all(np.isfinite(self.w) & (self.w > 0)):
            raise ValueError("invalid slot density")
        self.dw = np.roll(self.w, -1)-self.w
        self.cum = np.r_[0., np.cumsum(self.w+.5*self.dw)]
        self.count = round(self.cum[-1])
        if self.count < 4 or abs(self.cum[-1]-self.count) > 1e-8:
            raise ValueError("loop must close at an integer count")

    def index(self, phase):
        phase = np.asarray(phase) % self.count
        j = np.minimum(N-1, np.searchsorted(self.cum, phase, side="right")-1)
        f = phase-self.cum[j]
        return j + 2*f/(self.w[j]+np.sqrt(self.w[j]**2+2*f*self.dw[j]))

    def phase(self, x):
        x = np.asarray(x)
        j = np.floor(x).astype(int)
        f = x-j
        return (j//N)*self.count+self.cum[j%N]+f*(self.w[j%N]+.5*f*self.dw[j%N])

    def __call__(self, phase):
        return self.path(self.index(phase))
