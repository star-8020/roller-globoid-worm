"""How many rollers before the train gets squeezed at low speed: several counts, two random starts.  python3 count.py CIRCUIT.npz OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
C = load(sys.argv[1]); CASES = [(n, v, s) for v, t in ((60., 4.),) for s in (1, 2) for n in (146, 152, 154, 155, 156, 157, 158, 162)]+[(n, 120., 1) for n in (152, 154, 156, 158, 162)]+[(n, 15., 1) for n in (154, 158, 162)]
def job(a): n, v, s = a; return a, measure(simulate(C, n, rpm=v, how='random', seed=s, turns={60.: 3.6, 120.: 6., 15.: 1.2}[v], warm={60.: 1., 120.: 1.5, 15.: .35}[v]), C)
if __name__ == '__main__':
    simulate(C, 150, turns=.01, warm=0); out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'play flow force slip_pct use45 drag Fmean F99 Fmax lipmax gapmax'.split()}); pickle.dump(out, open(sys.argv[2], 'wb'))
