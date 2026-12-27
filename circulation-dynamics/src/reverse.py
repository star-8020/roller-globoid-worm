"""Share of the load carried at full speed against roller count, the direction in which gaps gather in the load zone.  python3 reverse.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
C = load((os.path.dirname(sys.argv[1]) or '.')+'/A1.npz'); CASES = [(n, v, s) for v in (-660., -330.) for n in (148, 150, 152, 154, 156, 158, 162) for s in ((1, 2) if v == -660 else (1,))]
def job(a): n, v, s = a; r = simulate(C, n, rpm=v, how='random', seed=s, turns=9 if v < -600 else 5, warm=3 if v < -600 else 2); g = r['gm'][:749]; return a, measure(r, C), g[:, 2]/np.maximum(g[:, 0], 1)
if __name__ == '__main__':
    out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'flow force low1 low10 noload drag F99 gapmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
    for a, m, g in out: print(a, 'mean gap by 50 mm', [round(float(g[k:k+50].mean()), 2) for k in range(0, 749, 50)]) if a[0] in (150, 162) and a[2] == 1 else None
