"""Independent 3-D check that no fixed tooth flank conforms to the worm groove through the mesh.
Worm raceway as a triangulation-free point cloud, rigid motion by rotation matrices; best conceivable flank for each wheel
angle alone is the raceway itself, so the misfit between two wheel angles after the BEST rigid shift along the normal
(the only freedom a rotating wheel leaves) is a lower bound for the gap any fixed flank must have."""
import numpy as np
from scipy.interpolate import griddata
a, r2, r1, i, pa = 200., 150., 50., 20., np.radians(15); D, L = 4., 12.
def Rz(t): c, s = np.cos(t), np.sin(t); return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])        # wheel turns so that tooth at (sin t, cos t)
def Rx(t): c, s = np.cos(t), np.sin(t); return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
def roller_axis(q, y):
    c = np.array([r2*np.sin(q), r2*np.cos(q), 0]); rho = a - r2*np.cos(q); v = np.array([-r2*np.cos(q), r2*np.sin(q), -i*rho]); t = v/np.linalg.norm(v)
    er = np.array([np.sin(q), np.cos(q), 0]); m = np.cross(t, er); m /= np.linalg.norm(m); e = np.cross(m, t); return c + y*(np.cos(-pa)*e + np.sin(-pa)*m)
O = np.array([0, a, 0])
def cloud(t, n=400):                                          # groove mid-surface near the tooth at wheel angle t, in tooth coordinates
    P = []
    for q in np.linspace(t - .045, t + .045, n):
        for y in np.linspace(-L*.7, L*.7, 9):
            X = O + Rx(i*(t - q))@(roller_axis(q, y) - O); s, c = np.sin(t), np.cos(t); P.append([X[0]*s + X[1]*c - r2, X[2], X[0]*c - X[1]*s])
    return np.array(P)
z = np.linspace(-17, 17, 35)
def prof(t, R0=0.): P = cloud(t); rr = r1 - R0; R = a - np.sqrt(rr**2 - z**2) - r2; return griddata(P[:, :2], P[:, 2], np.c_[R, z], method="cubic")
T = {k: prof(np.radians(k)) for k in (-15, -7.5, 0, 7.5, 15)}
for k in (-7.5, 0, 7.5, 15):
    d = (T[k] - T[-15])*np.cos(pa); d -= np.polyfit(z, d, 1)[1]*0 + d[17]; print(f"wheel {k:+} deg against -15 deg: mismatch at z=+-17 mm {1e3*d[0]:.0f}, {1e3*d[-1]:.0f} um; at +-8.5 mm {1e3*d[8]:.0f}, {1e3*d[-9]:.0f}; formula z^2/2rho*sin diff", round(1e3*17**2/100*(np.sin(np.radians(k)) + np.sin(np.radians(15)))*np.cos(pa)))
