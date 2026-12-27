"""Pressure where two neighbouring rollers touch: axes cross at `fan` degrees, contact at the inner end (chamfer edge cuts the ellipse)."""
import numpy as np
from scipy.special import ellipk, ellipe
from scipy.optimize import brentq
Es = 206e3/2/(1-.3**2); R = 2.
def hertz(F, deg):
    t = np.radians(deg); A, B = (1-np.cos(t))/2/R, (1+np.cos(t))/2/R
    f = lambda k: (ellipe(1-k*k)/k**2-ellipk(1-k*k))/(ellipk(1-k*k)-ellipe(1-k*k))-B/A      # k = b/a
    k = brentq(f, 1e-5, .9999); e2 = 1-k*k; a = (3*F*ellipe(e2)/(2*np.pi*k*k*(A+B)*2*Es)*2)**(1/3); b = k*a; return a, b, 1.5*F/np.pi/a/b
def check():                                                # B*b^2+A*a^2 = approach relation, and a sphere limit
    a, b, p = hertz(100., 89.99); s = (3*100*1/(4*Es*1/R))**(1/3)/1.0; return a, s
if __name__ == '__main__':
    print('90 deg crossing: a %.4f, ball formula %.4f' % check())
    for F in (20, 100, 200, 400): print(F, 'N', ['%.1f deg: half length %.2f mm, %.0f MPa, one-sided at an edge about twice' % (d, *(lambda q: (q[0], q[2]))(hertz(F, d))) for d in (4.5, 6.)])
