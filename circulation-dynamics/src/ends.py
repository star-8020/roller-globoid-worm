"""Full circuit (158, 162 rollers) with raceway ends that let go gently (0, 12, 20 um over the last 4 deg of wheel angle).  python3 ends.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
D = os.path.dirname(sys.argv[1]) or '.'; f = lambda e: D+('/A1_ends%d.npz' % e if e else '/A1.npz')
CASES = [(n, e, 15.) for e in (12, 20) for n in (158, 162)]+[(n, e, 60.) for e in (12, 20) for n in (158, 162)]+[(162, e, v) for e in (12, 20) for v in (-660., 660.)]
def job(a): n, e, v = a; t = {15.: (1.3, .35), 60.: (3., 1.)}.get(v, (9, 3)); return a, measure(simulate(load(f(e)), n, rpm=v, how='random', seed=1, turns=t[0], warm=t[1]), load(f(e)))
if __name__ == '__main__':
    out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'flow force low1 low10 slip_pct use45 drag Fmean F99 Fmax lipmax gapmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
