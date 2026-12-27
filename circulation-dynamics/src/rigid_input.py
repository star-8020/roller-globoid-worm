"""Input for rigid.cpp, taken from the user's solver directly: raw path stations and its own solid-to-solid separation test."""
import sys, os
import numpy as np
SOLVER = os.environ.get('SOLVER', './rgw320'); sys.path.insert(0, SOLVER)
from circulation.solve import restore
from circulation.clearance import separation
from circulation.model import Roller
c = np.load(sys.argv[1]); m = restore(SOLVER+'/example')['A1']; ds = .25
x = np.linspace(0, 184, 184*200+1); p = m.path(x)[0]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; L = s[-1]; n = int(L/ds); g = np.arange(n)*L/n; X = np.interp(g, s, x)
P, U = m.path(X); lo, hi = np.full(n, 3.2), np.full(n, 6.2); r = Roller()
for _ in range(40):
    q = (lo+hi)/2; Y = np.interp((g+q) % L, s, x); ok = separation(P, U, *m.path(Y % 184), r) > 0; hi = np.where(ok, q, hi); lo = np.where(ok, lo, q)
print('touching distance here minus circuit.py, mm: max', np.abs(hi-np.interp(g, c['s'], c['d0'])).max(), 'mean', (hi-np.interp(g, c['s'], c['d0'])).mean(), 'rollers touching all round', (1/hi).sum()*L/n)
with open(sys.argv[2], 'wb') as f:
    np.array([n, c['N'].shape[2], len(c['s']), len(c['torques'])], np.int32).tofile(f); np.array([L, c['dl'][0], c['dl'][1]-c['dl'][0], c['load'], c['s'][1]]).tofile(f)
    np.c_[P, U, hi].astype(float).tofile(f); c['torques'].astype(float).tofile(f); c['N'].astype(float).tofile(f)
