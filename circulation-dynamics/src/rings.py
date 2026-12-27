"""Two circuits side by side as rings: film and still.  python3 rings.py CIRCUIT.npz OUTDIR"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib.collections import LineCollection; from matplotlib.patches import Wedge
from matplotlib import font_manager as fm; from multiprocessing import Pool; import subprocess, shutil
plt.rcParams.update({'font.family': 'NanumGothic', 'axes.unicode_minus': False}); INK, SUB, BLUE, HOT, GREY = '#191919', '#666666', '#257de0', '#f47230', '#a9b0b8'
C = load(sys.argv[1]); OUT = sys.argv[2]; L = float(C['L']); NS = (162, 150); RPM = 60.; EV = 8000; FPS = 25
def sim(n): return simulate(C, n, rpm=RPM, how='random', seed=1, turns=4.3, warm=1., every=EV)
def draw(ax, tr, n, k):
    s, F, psi = tr[k, 2:2+n], tr[k, 2+2*n:2+3*n], tr[k, 1]; a = np.pi/2-(s % L)/L*2*np.pi; ax.clear(); ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.32, 1.32); ax.set_ylim(-1.32, 1.42)
    e = 90-float(C['load'])/L*360; ax.add_patch(Wedge((0, 0), 1.17, e, 90, width=.34, fc='#eaf2fc', ec='none')); ax.add_patch(Wedge((0, 0), 1.17, 90, 360+e, width=.34, fc='#f1f1f1', ec='none'))
    F = np.maximum(F, np.roll(F, 1)); x = (s % L); d = (np.interp(x, C['s'], np.unwrap(C['alpha']))+psi) % (2*np.pi)-np.pi; j = np.clip((x/C['s'][1]).astype(int), 0, len(C['s'])-1); y = (d-C['dl'][0])/(C['dl'][1]-C['dl'][0]); ok = (y >= 0) & (y < len(C['dl'])-1); N = np.where(ok, C['N'][2][j, np.where(ok, y, 0).astype(int)], 0)
    c = np.where(N > 20, BLUE, np.where(F > 30, HOT, GREY)); w = np.where(N > 20, 4.2, np.where(F > 30, 3.6, 2.8)); p = np.stack([np.cos(a), np.sin(a)], -1); ax.add_collection(LineCollection(np.stack([p*.88, p*1.12], 1), colors=c, linewidths=w, capstyle='round'))
    ax.text(0, .22, f'롤러 {n}개', ha='center', fontsize=25, weight='bold', color=INK); ax.text(0, -.02, '서로 세게 미는 롤러', ha='center', fontsize=14, color=SUB); ax.text(0, -.27, f'{int((F > 30).sum())}개', ha='center', fontsize=25, weight='bold', color=INK)
def frame(k):
    global R
    fig, ax = plt.subplots(1, 2, figsize=(12.8, 7.2), dpi=100); fig.subplots_adjust(0, .09, 1, .87, 0)
    for a, n in zip(ax, NS): draw(a, R[n], n, k)
    fig.text(.5, .935, '천천히 돌 때: 덜 채우면 롤러끼리 덜 밀어요', ha='center', fontsize=25, weight='bold', color=INK); fig.text(.5, .885, '회로 하나를 고리로 펴서 본 모습. 웜 60 rpm (테이블 3 rpm)을 느리게 재생', ha='center', fontsize=14, color=SUB)
    for x, c, t in ((.2, BLUE, '휠에 눌려 구르는 롤러'), (.43, HOT, '30 N 넘게 서로 미는 롤러'), (.67, GREY, '힘을 받지 않는 롤러')): fig.lines.append(plt.Line2D([x, x], [.055, .09], color=c, lw=5, transform=fig.transFigure)); fig.text(x+.01, .072, t, va='center', fontsize=14, color=INK)
    fig.text(.985, .012, '하늘색 띠: 하중 구간, 회색 띠: 돌아오는 길. 162개 쪽이 밀리는 순간은 전체 시간의 일부예요. 계산 결과이고 시험하지 않았어요', ha='right', fontsize=10.5, color=SUB); fig.savefig(f'{OUT}/f/{k-K0:04d}.png'); plt.close(fig)
if __name__ == '__main__':
    os.makedirs(OUT+'/f', exist_ok=True)
    with Pool(2) as p: R = dict(zip(NS, p.map(sim, NS)))
    R = {n: r['trace'] for n, r in R.items()}; K0 = int(2.5/EV/1e-6); K1 = min(len(R[n]) for n in NS)-1; cnt = lambda n: [(R[n][k, 2+2*n:] > 30).sum() for k in range(K0, K1)]
    print({n: (np.mean(np.array(cnt(n)) > 0), max(cnt(n))) for n in NS}, K1-K0)
    with Pool(4) as p: p.map(frame, range(K0, K1), 8)
    best = K0+int(np.argmax(cnt(162))); shutil.copy(f'{OUT}/f/{best-K0:04d}.png', OUT+'/롤러_고리.png')
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(FPS), '-i', OUT+'/f/%04d.png', '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '20', OUT+'/롤러_움직임.mp4'], check=True)
