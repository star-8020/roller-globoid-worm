"""Start, run, stop, wait, reverse, stop; and rocking to and fro.  python3 events.py CIRCUIT.npz OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
from multiprocessing import Pool
C = load(sys.argv[1]); w = 660*np.pi/30
P = [[0, 0], [.2, w], [.7, w], [.8, 0], [1., 0], [1.2, -w], [1.7, -w], [1.8, 0], [1.9, 0]]          # full speed in 0.2 s (rate assumed)
Q = [[0, 0], [.1, 300*np.pi/30], [.12, 0], [.2, 0], [.22, -300*np.pi/30]]                                # sudden stop in 0.02 s and sudden reverse
R = [[0, 0]]+[[.1*(i+1)-.05*0, (10. if i % 2 == 0 else -10.)] for i in range(20)]                      # rocking about +-29 deg, 5 times a second
CASES = [(name, n, T, p, te) for name, p, te in (('cycle', P, 1.9), ('sudden', Q, .5), ('rocking', R, 2.)) for n, T in ((158, 765.), (158, -765.), (162, 765.), (154, 765.))]
def job(a):
    name, n, T, p, te = a; r = simulate(C, n, torque=T, prof=p, turns=te, warm=0., every=int(.002/1e-6)); return name, n, T, measure(r, C), r['trace'], r['ev'][:, :3].astype(np.float32)
if __name__ == '__main__':
    simulate(C, 150, turns=.01, warm=0); out = []
    with Pool(4) as q:
        for o in q.imap(job, CASES): out.append(o); m = o[3]; print(o[:3], 'Fmax %.0f F99 %.0f lipmax %.0f gapmax %.1f drag %.3f' % (m['Fmax'], m['F99'], m['lipmax'], m['gapmax'], m['drag']), flush=True); pickle.dump(out, open(sys.argv[2], 'wb'))
