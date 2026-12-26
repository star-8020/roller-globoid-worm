"""Figure of the settled layout: half-worm shifted about the wheel axis while adjusting, then clamped. python3 fig_clamp.py ko|en"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, FancyArrowPatch
ko = (sys.argv[1] if len(sys.argv) > 1 else "ko") == "ko"
if ko: import koreanize_matplotlib
T = lambda k, e: k if ko else e
INK, MUT, BLUE, ORG = "#1f1f1e", "#6b6a66", "#257de0", "#f47230"
FIX, ADJ, WH, HOU, BUS = "#d5dae1", "#c6dcf6", "#e6eaee", "#b9b7b0", "#f2d9a0"
a, r2, z2, pa = 100., 75., 24, np.radians(20)
f = plt.figure(figsize=(14, 7.4), facecolor="white"); A = f.add_axes([.005, .13, .66, .79]); A.set_aspect("equal"); A.axis("off"); A.set_xlim(-84, 88); A.set_ylim(38, 149)
P_ = lambda q, fc, z, lw=1, **k: A.add_patch(Polygon(q, closed=True, fc=fc, ec=INK, lw=lw, zorder=z, **k))
def box(x0, x1, y0, y1, fc, z): P_([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], fc, z)
for s, fc in ((-1, FIX), (1, ADJ)):
    q = np.radians(np.linspace(1.1, 31, 100))*s; lo = np.c_[(r2-2.6)*np.sin(q), (r2-2.6)*np.cos(q)]; P_(np.r_[lo, np.c_[lo[:, 0], 2*a-lo[:, 1]][::-1]], fc, 1.2)
x1 = (r2-2.6)*np.sin(np.radians(31)); box(-78, -x1, a-10, a+10, FIX, 1.1); box(x1, 80, a-10, a+10, ADJ, 1.1)
# pilot stub with tongue
box(-1.5, 17, a-7, a+7, FIX, 2); P_([[-1.5, a+7], [5, a+7], [5, a+13], [-1.5, a+13]], FIX, 2); P_([[-1.5, a-13], [5, a-13], [5, a-7], [-1.5, a-7]], FIX, 2)
# wheel
q = np.radians(np.linspace(-41, 41, 200)); ri = r2-5.2; A.add_patch(Polygon(np.r_[np.c_[ri*np.sin(q), ri*np.cos(q)], np.c_[41*np.tan(q[::-1]), 41+0*q]], fc=WH, ec="none", zorder=3)); A.plot(ri*np.sin(q), ri*np.cos(q), color=INK, lw=1, zorder=3.5)
tn, ht = np.tan(pa), 3.3
for deg in (-37.5, -22.5, -7.5, 7.5, 22.5, 37.5):
    t = np.radians(deg); er, et = np.array([np.sin(t), np.cos(t)]), np.array([np.cos(t), -np.sin(t)]); P = lambda R, s: (r2+R)*er + s*et; s = 1 if deg > 0 else -1; mesh = abs(deg) < 30; d = 3.2
    if mesh:
        g = {s: 3.4 + d/np.cos(pa), -s: 4.4}; P_([P(-4.4, -g[-1]-4.4*tn), P(4.2, -g[-1]+4.2*tn), P(4.2, g[1]-4.2*tn), P(-4.4, g[1]+4.4*tn)], "white", 2.5, .9)
    A.add_patch(Polygon([P(-5.4, -3.4-5.4*tn), P(ht, -3.4+ht*tn), P(ht, 3.4-ht*tn), P(-5.4, 3.4+5.4*tn)], fc=WH, ec="none", zorder=4))
    for m in (-1, 1): A.plot(*np.array([P(-5.2, m*(3.4+5.2*tn)), P(ht, m*(3.4-ht*tn))]).T, color=INK, lw=1, zorder=5)
    A.plot(*np.array([P(ht, -3.4+ht*tn), P(ht, 3.4-ht*tn)]).T, color=INK, lw=1, zorder=5)
    if mesh:
        e = np.cos(pa)*er - s*np.sin(pa)*et; n = s*np.cos(pa)*et + np.sin(pa)*er; C = P(0, s*3.4) + n*d/2; P_([C+2.4*e+n*d/2, C-2.4*e+n*d/2, C-2.4*e-n*d/2, C+2.4*e-n*d/2], ORG if s < 0 else BLUE, 6, .8); A.plot(*np.array([C-3.2*e, C+3.2*e]).T, color=INK, lw=.7, ls=(0, (6, 2, 1, 2)), zorder=7)
# fixed bushing A, housing
for m in (-1, 1):
    y = lambda u, v: sorted((a+m*u, a+m*v)); box(-68, -x1-4, *y(17, 27), HOU, 1); box(-66, -x1-4, *y(10, 17), BUS, 1.3); box(-x1-4, -x1, *y(10, 23), BUS, 1.3)
# adjustable bushing B in its block; the block slides on an arc seat centred on the wheel axis
Rs = 88; ang = np.radians(np.linspace(np.degrees(np.arcsin((x1+4)/Rs)), 52.5, 40)); arc = np.c_[Rs*np.sin(ang), Rs*np.cos(ang)]
P_(np.r_[arc, [[arc[-1, 0], 127], [x1+4, 127]]], "#dbe9fb", 1); band = np.radians(np.linspace(28.5, 57, 60)); P_(np.r_[np.c_[Rs*np.sin(band), Rs*np.cos(band)], np.c_[81.5*np.sin(band[::-1]), 81.5*np.cos(band[::-1])]], HOU, 3.8)
for m in (-1, 1): y = sorted((a+m*10, a+m*17)); box(x1+4, arc[-1, 0]-2, *y, BUS, 1.4); box(x1, x1+4, *sorted((a+m*10, a+m*23)), BUS, 1.4)
for px, py in ((55, 121.5), (57, 76)):
    u = np.array([-py, px])/np.hypot(px, py); w = np.array([u[1], -u[0]]); th = np.linspace(-np.pi/2, np.pi/2, 20); cap = [np.array([px, py]) + k*2.4*u + 2.5*(np.cos(q)*k*u + np.sin(q)*k*w) for k in (1, -1) for q in th]
    P_(cap, "white", 4, 1); A.add_patch(Circle((px, py), 2.0, fc=MUT, ec=INK, lw=1, zorder=5))
A.plot([-83, 86], [a, a], color=MUT, lw=.8, ls=(0, (8, 3, 1, 3)), zorder=8)
q = np.radians(np.linspace(28.5, 19, 30)); R = 153; A.plot(R*np.sin(q), R*np.cos(q), color=BLUE, lw=2.2, zorder=8); A.add_patch(FancyArrowPatch((R*np.sin(q[-3]), R*np.cos(q[-3])), (R*np.sin(q[-1]), R*np.cos(q[-1])), arrowstyle="-|>", mutation_scale=15, color=BLUE, lw=2, zorder=8))
def n(x, y, s, tx, ty): A.plot([x, tx], [y, ty], color=MUT, lw=.8, zorder=9); A.add_patch(Circle((tx, ty), 3, fc="white", ec=MUT, lw=1, zorder=9)); A.text(tx, ty-.15, s, ha="center", va="center", fontsize=10, color=INK, zorder=10)
n(-20, 113, "1", -26, 139); n(20, 113, "2", 26, 139); n(-9.3, 71.5, "3", -13, 52); n(-13.6, 75.5, "4", -56, 58); n(13.6, 75.5, "5", 22, 52); n(3, 109, "6", 0, 139); n(-52, 113, "7", -60, 136); n(50, 114, "8", 46, 136); n(55, 121.5, "9", 74, 128); n(66, 53, "10", 78, 62); n(0, 60, "11", -30, 48)
f.text(.02, .95, T("부싱을 살짝 옮겨 백래시를 없애고 클램프하는 구조", "Shift one bushing slightly, take out the backlash, clamp"), fontsize=14, color=INK)
f.text(.02, .035, T("1 고정 반쪽 웜   2 조정 반쪽 웜   3 휠과 한 몸인 경사 이   4 고정 루프   5 조정 루프   6 끼워 맞춤 축과 맞물림 턱(두 반쪽 연결)\n7 고정 부싱   8 조정 부싱과 블록   9 긴 구멍과 클램프 볼트   10 웜휠 축이 중심인 원호 자리   11 휠      (롤러 회수로는 생략, 비례는 개념도)",
  "1 fixed half-worm   2 adjustable half-worm   3 tapered tooth, one piece with the wheel   4 fixed loop   5 adjustable loop   6 pilot and tongue joining the halves\n7 fixed bushing   8 adjustable bushing in its block   9 slots and clamp bolts   10 arc seat centred on the wheel axis   11 wheel      (return ducts not shown; schematic)"), fontsize=10, color=MUT, linespacing=1.7)
f.text(.7, .74, T("조정 순서", "Adjustment"), fontsize=13, color=INK)
f.text(.7, .70, T("1. 클램프 볼트 9를 푼다.\n\n2. 블록 8을 화살표 쪽으로 정해진 힘만큼 민다.\n    백래시와 축 방향 틈새가 함께 없어진다.\n\n3. 웜을 몇 바퀴 돌려 자리를 잡는다.\n\n4. 민 채로 볼트 9를 조인다.\n\n\n백래시 20 μm를 없애는 이동량\n    웜 축 방향 27 μm, 휠 반대쪽 16 μm\n    (웜휠 축 기준 0.92분)",
  "1. Loosen the clamp bolts 9.\n\n2. Push block 8 along the arrow with a set force.\n    Backlash and end play close together.\n\n3. Turn the worm a few times to seat it.\n\n4. Keep pushing and tighten the bolts 9.\n\n\nTravel that removes 20 µm of backlash\n    27 µm along the worm, 16 µm away from the wheel\n    (0.92 arcmin about the wheel axis)"), fontsize=11, color=INK, va="top", linespacing=1.35)
f.savefig(f"fig_clamp_{'ko' if ko else 'en'}.png", dpi=140)
