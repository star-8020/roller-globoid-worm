"""The chosen count under harder conditions: slower, reverse, unloaded loop, more friction.  python3 margin.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
B = load((os.path.dirname(sys.argv[1]) or '.')+'/A1.npz'); S = dict(turns=1.5, warm=.4); HI = dict(mu_t=.08, mu_g=.2, mu_e=.2, mu_rr=.2)
CASES = [(n, 15., 765., s, {}) for n in (150, 152) for s in (1, 2)]+[(148, 15., 765., 2, {}), (148, 6., 765., 1, {}), (148, -15., 765., 1, {}), (148, 15., -765., 1, {}), (148, 15., 765., 1, HI), (142, 15., 765., 1, HI), (148, 60., 765., 1, HI), (142, 6., 765., 1, {})]
def job(a): n, v, T, s, kw = a; return a, measure(simulate(B, n, rpm=v, torque=T, how='random', seed=s, **(S | (dict(turns=1., warm=.3, k=1e4, dt=2e-6) if v == 6 else dict(turns=3., warm=1.) if v == 60 else {})), **kw), B)
if __name__ == '__main__':
    out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); print(*o[0][:4], 'dry' if o[0][4] else '', end=' '); show({k: o[1][k] for k in 'play flow force low1 low10 slip_pct use45 drag Fmean F99 Fmax lipmax gapmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
