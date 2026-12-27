"""One picture of the results: squeezing against roller count; what the lightly loaded circuit does at full speed.  python3 figure.py OUTDIR"""
import sys, pickle, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'NanumGothic', 'axes.unicode_minus': False}); INK, SUB, B, O, G = '#191919', '#666666', '#257de0', '#f47230', '#d9d9d9'; D = sys.argv[1]; L = lambda f: pickle.load(open(f'{D}/{f}.pkl', 'rb'))
P = {15.: {}, 60.: {}}
for (n, v, s), m in L('count'):
    if v in P: P[v].setdefault(n, []).append(m['F99'])
for (n, v, T, s, kw), m in L('margin'):
    if v == 15 and T == 765 and not kw: P[15.].setdefault(n, []).append(m['F99'])
S = {(p, abs(T)): m['flow'] for (p, T, v, kw), m in L('skid') if v == 660 and not kw}; V = {}; S[12, 765] = next(o[2]['flow'] for o in L('sweep') if o[1]['n'] == 158 and o[1]['rpm'] == 660 and o[1]['torque'] == -765)
for (n, v, s), m, g in L('reverse'):
    if v == -660: V.setdefault(n, []).append(100*m['force'])
fig, ax = plt.subplots(1, 3, figsize=(17.5, 6.2)); fig.subplots_adjust(.045, .13, .985, .74, .2)
for a in ax: a.spines[['top', 'right']].set_visible(False); a.spines[['left', 'bottom']].set_color(G); a.tick_params(colors=SUB, labelsize=12, length=0); a.grid(axis='y', color='#ececec', lw=1); a.set_axisbelow(True)
def line(a, d): n = sorted(d); a.plot(n, [np.mean(d[k]) for k in n], color=B, lw=2, marker='o', ms=9, mec='white', mew=1.5); a.set_xlabel('회로 하나에 넣는 롤러 수 (꽉 채우면 168개)', fontsize=12.5, color=SUB); return n
a = ax[0]; line(a, P[15.]); a.set_ylim(0, 210); a.set_ylabel('N (시간의 99 %는 이보다 작음)', fontsize=12.5, color=SUB); a.annotate('162개: 약 180 N', (162, np.mean(P[15.][162])), (162, 193), ha='right', fontsize=13, color=INK); a.text(150, 14, '150개: 약 4 N', ha='center', fontsize=13, color=INK)
a = ax[1]; line(a, V); a.set_ylim(0, 115); a.set_ylabel('고르게 채웠을 때와 비교 (%)', fontsize=12.5, color=SUB); a.text(162, 102, '162개: 98 %', ha='right', fontsize=13, color=INK); a.text(150, 64, '150개: 78 %', ha='center', fontsize=13, color=INK)
a = ax[2]; T = [200, 300, 400, 500, 600, 765]; a.plot(T, [100*S[12, t] for t in T], color=B, lw=2, marker='o', ms=9, mec='white', mew=1.5, label='지금 예압 0.012 mm'); a.plot([765], [100*S[16, 765]], ls='', marker='D', ms=10, color=O, mec='white', mew=1.5, label='예압 0.016 mm'); a.set_ylim(0, 115); a.set_xlim(170, 800); a.legend(frameon=False, fontsize=12.5, loc='lower left')
a.annotate('구르지 못하고 미끄러짐', (755, 100*S[12, 765]), (600, 33), ha='right', va='center', fontsize=13, color=INK, arrowprops=dict(arrowstyle='-', color=SUB)); a.set_xlabel('테이블 토크 (N·m)', fontsize=12.5, color=SUB); a.set_ylabel('제대로 구를 때와 비교한 롤러 속도 (%)', fontsize=12.5, color=SUB)
for x, h, u in ((.045, '1. 덜 채우면 롤러끼리 덜 밀어요', '아주 느릴 때(테이블 0.75 rpm) 롤러끼리 미는 힘'), (.373, '2. 그 대신 빠를 때 하중이 줄어요', '최고 속도(테이블 33 rpm)에서 회로가 받치는 하중, 불리한 방향'), (.701, '3. 센 토크로 빨리 돌리면 미끄러져요', '최고 속도에서 힘을 받지 않는 쪽 회로의 롤러 속도')): fig.text(x, .92, h, fontsize=18, weight='bold', color=INK); fig.text(x, .865, u, fontsize=12.5, color=SUB); fig.text(x, .825, '', fontsize=12)
fig.text(.985, .015, '계산 결과이고 시험하지 않았어요. 마찰계수는 가정값', ha='right', fontsize=11, color=SUB); fig.savefig(D+'/한눈에_보기.png', dpi=130)
