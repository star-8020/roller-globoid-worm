"""All steady cases; results in out/sweep.pkl.  python3 sweep.py CIRCUIT.npz OUT.pkl [cores]"""
import sys, os, pickle, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
C = load(sys.argv[1]); FAST = dict(rpm=660., turns=10, warm=3); SLOW = dict(rpm=60., turns=4, warm=1)
HI = dict(mu_t=.08, mu_g=.2, mu_e=.2, mu_rr=.2); LO = dict(mu_t=.03, mu_g=.05, mu_e=.05, mu_rr=.05)
def cases():
    for v in (SLOW, FAST):
        for n in (150, 154, 158, 160, 162, 164, 166): yield 'count', dict(n=n, torque=765., **v)
        for n in (158, 162):
            for T in (-765., 0.): yield 'load', dict(n=n, torque=T, **v)
            for T in (765., -765.): yield 'reverse', dict(n=n, torque=T, **(v | dict(rpm=-v['rpm'])))
            yield 'dry', dict(n=n, torque=765., **v, **HI); yield 'slippery', dict(n=n, torque=765., **v, **LO); yield 'cover', dict(n=n, torque=765., **v, cover=1.)
    yield 'dry', dict(n=154, torque=765., **SLOW, **HI); yield 'dry-unloaded', dict(n=158, torque=-765., **SLOW, **HI); yield 'mid', dict(n=158, torque=765., rpm=200., turns=6, warm=2)
def job(a):
    tag, k = a; r = simulate(C, **k); return tag, k, measure(r, C), r['gm'], r['hist'], r['ev'][:, 1:3].astype(np.float32)
if __name__ == '__main__':
    simulate(C, 150, turns=.01, warm=0); J = list(cases()); out = []
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as p:
        for o in p.imap_unordered(job, J):
            out.append(o); print(o[0], {k: v for k, v in o[1].items() if k in ('n', 'rpm', 'torque')}, end=' | '); show({k: o[2][k] for k in 'flow noload force force_min slip_pct use45 drag Fmean F99 Fmax gapmean gapmax lip lipmax hitmax'.split()}); pickle.dump(out, open(sys.argv[2], 'wb'))
