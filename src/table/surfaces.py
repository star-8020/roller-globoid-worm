"""Write tooth flank and worm raceway of the prototype as points, and check them with separate 3-D kinematics."""
import numpy as np
from flank import *
from geometry import normal_factor
from results import DESIGNS, FLANKS
from sizing import tooth
from scipy.interpolate import RegularGridInterpolator as RI
P, c = DESIGNS["wheel 320"], FLANKS["wheel 320"]; p, q, z, R, F = family(P, 121); H = F[60] + np.tensordot(c, basis(z, R), 1); w = -(F-H).min(1)
a, r2, r1, i, pa, D = P.a, p.r2, p.r1, p.ratio, np.radians(P.pa), P.D; O = np.array([0, a, 0])
def ax(q, y):                                               # own kinematics, not geometry.py
    s, k = np.sin(q), np.cos(q); C = np.stack([r2*s, r2*k, 0*q], -1); rho = a - r2*k; v = np.stack([-r2*k, r2*s, -i*rho], -1); t = v/np.linalg.norm(v, axis=-1, keepdims=True)
    er = np.stack([s, k, 0*q], -1); m = np.cross(t, er); m /= np.linalg.norm(m, axis=-1, keepdims=True); e = np.cross(m, t); u = np.cos(pa)*e - np.sin(pa)*m; n = np.cross(u, t)
    return C + y[..., None]*u, n*np.sign((n*np.stack([k, -s, 0*q], -1)).sum(-1, keepdims=True))
def rot(X, g): y, zz = X[..., 1]-a, X[..., 2]; return np.stack([X[..., 0], a + y*np.cos(g) - zz*np.sin(g), y*np.sin(g) + zz*np.cos(g)], -1)
W, Hf = RI((q, R), w, bounds_error=False, fill_value=None), RI((z, R), H, bounds_error=False, fill_value=np.nan)
Q, Y = np.meshgrid(np.linspace(-p.wrap, p.wrap, 1201), np.linspace(-P.L/2, P.L/2, 5)*.98, indexing="ij"); arg = (F-H+w[:, None]).argmin(1); TC = np.array([[q[u] - z[arg[u, v]]/(i*p.rho(q[u])) for v in range(NR)] for u in range(len(q))]); TCf = RI((q, R), TC, bounds_error=False, fill_value=None, method="nearest")
def relief(q_, y_, N):                                        # model relief w is tangential height x normal factor; turn it into a true normal offset
    e_ = np.stack([q_, y_*np.cos(pa)], -1); t = TCf(e_); Nr = rot(N + O, i*(t-q_)) - O; return W(e_)*np.abs(Nr[..., 0]*np.cos(t) - Nr[..., 1]*np.sin(t))/normal_factor(p, t)
X, N = ax(Q, Y); X = X + N*relief(Q, Y, N)[..., None]
mn, touch = [], np.full(Q.shape, 9.)
for t in np.radians(np.linspace(-16, 16, 641)):
    V = rot(X, i*(t-Q)); s, k = np.sin(t), np.cos(t); Tt, zz = V[..., 0]*k - V[..., 1]*s, V[..., 2]; dep = r1 - np.hypot(a - (V[..., 0]*s + V[..., 1]*k), zz)
    Nt = rot(N + O, i*(t-Q)) - O; nf = normal_factor(p, t); ok = (np.abs(zz) < z[-1]*.99) & (V[..., 1] < a) & (np.abs(t-Q) < np.radians(2.5)) & (np.abs(dep) < R[-1]*1.001) & (np.abs(t-Q) < np.radians(2.5))
    g = Tt*nf - Hf(np.stack([zz, np.clip(dep, R[0], R[-1])], -1)); g[~ok] = 9.; mn.append(np.nanmin(g)); touch = np.fmin(touch, g)
inner = np.abs(np.degrees(Q)) < 14
print("smallest gap over the whole mesh, um:", round(1e3*min(mn), 2), "| largest remaining gap of any worm strip at its best moment, um:", round(1e3*np.nanmax(np.nanmin(np.where(inner, touch, np.nan), axis=1)), 2), "| relief range", round(1e3*np.ptp(w)), "um")
# export: tooth coordinates radial (from wheel axis), tangential (0 = tooth centre plane), axial; contact face of the +flank
tp = sum(tooth(P, 11.8)[:2])/2; ZZ, RR = np.meshgrid(z, R, indexing="ij"); depth = a - np.sqrt((r1-RR)**2 - ZZ**2); Hx = H/np.cos(pa)
Pm = np.stack([depth, Hx, ZZ], -1); du, dv = np.gradient(Pm, axis=0), np.gradient(Pm, axis=1); n = np.cross(du, dv); n /= np.linalg.norm(n, axis=-1, keepdims=True); n *= np.sign(n[..., 1:2])
off = tp/2 + D/2/np.cos(pa); fl = Pm - n*D/2; fl[..., 1] += off
np.savetxt("../../points/tooth_flank_points.csv", np.c_[fl.reshape(-1, 3), n.reshape(-1, 3)], delimiter=",", fmt="%.5f", header="radial_mm,tangential_mm,axial_mm,nr,nt,na  (one flank; the other: tangential -> -tangential, axial -> -axial)", comments="")
q2, y2 = np.meshgrid(np.radians(np.linspace(-15, 15, 721)), np.linspace(-P.L/2, P.L/2, 5), indexing="ij"); Xw, Nw = ax(q2, y2); Xw = Xw + Nw*(relief(q2, y2, Nw) + D/2)[..., None]; Xw = rot(Xw, -i*q2) - O
np.savetxt("../../points/worm_raceway_points.csv", np.c_[np.degrees(q2).ravel(), Xw.reshape(-1, 3)], delimiter=",", fmt="%.5f", header="wheel_angle_deg,x_along_worm_mm,y_mm,z_mm  (one raceway of one start, worm angle 0; pitch point of the roller row at tangential 0)", comments="")
print("tooth pitch thickness", round(tp, 3), fl.reshape(-1, 3).min(0), fl.reshape(-1, 3).max(0))
