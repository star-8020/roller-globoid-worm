"""Does the load share suffer when a gap passes?  Loop force relative to evenly spaced rollers at the same worm angle: lowest 1 % and 10 % of the time."""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
C = load(sys.argv[1])
def even(T, p):
    q = pack(C, T); S = np.arange(0, float(C['load']), .1); j = (S/q['ds']).astype(int); E = even_bins(C, T)[:, 0]+1; k = int(round(p*10)); h = np.zeros(400)
    for b in range(72):
        for f in (.1, .3, .5, .7, .9):
            d = (q['g'][j, 0]+(b+f)/36*np.pi) % (2*np.pi)-np.pi; y = (d-q['dl0'])/q['ddl']; ok = (y >= 0) & (y < q['N'].shape[1]-1); N = np.where(ok, q['N'][j, np.where(ok, y, 0).astype(int)], 0)
            for o in range(k): h[min(399, int(100*np.where(N[o::k] >= 0, N[o::k], 0).sum()/E[b]))] += 1
    return pct(h, .01, .01), pct(h, .1, .01)
def job(a): n, v = a; return a, measure(simulate(C, n, rpm=v, how='random', seed=1, turns=3.6 if v < 100 else 9, warm=1. if v < 100 else 3), C)
if __name__ == '__main__':
    print('evenly spaced 4.6 mm: 1 %%: %.2f  10 %%: %.2f of the mean' % even(765., 4.6), flush=True); simulate(C, 150, turns=.01, warm=0); out = []
    with Pool(4) as q:
        for o in q.imap(job, [(n, v) for v in (60., 660.) for n in (146, 152, 155, 162)]): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'play force low1 low10 noload drag F99'.split()}); pickle.dump(out, open(sys.argv[2], 'wb'))
