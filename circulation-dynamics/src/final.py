"""The recommended 150 rollers at full speed.  python3 final.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
D = os.path.dirname(sys.argv[1]) or '.'; CASES = [(p, v, T) for p, v, T in ((12, 660., 765.), (12, -660., 765.), (12, 660., -500.), (12, 200., -765.), (12, 330., -765.), (16, 660., -765.), (16, -660., -765.), (12, -660., -500.))]
def job(a): p, v, T = a; c = load(D+'/A1_pre%d.npz' % p); return a, measure(simulate(c, 150, rpm=v, torque=T, how='random', seed=1, turns=8 if abs(v) > 500 else 5, warm=3 if abs(v) > 500 else 2), c)
if __name__ == '__main__':
    out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'flow force low1 noload slip_pct use45 drag F99 Fmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
