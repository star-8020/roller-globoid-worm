"""Prototype drawing, Korean labels. python draw.py <font with Hangul>"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Polygon, Circle, Rectangle, Wedge
fm.fontManager.addfont(sys.argv[1]); plt.rcParams["font.family"] = fm.FontProperties(fname=sys.argv[1]).get_name(); plt.rcParams["axes.unicode_minus"] = False
INK, MUT, ORG, BLU, ST, WH, BUS, CAP = "#191919", "#5f5f5f", "#f47230", "#257de0", "#d9e0e7", "#cfe0f6", "#f2d9a0", "#e9e4d8"
a, r2, r1, D, L, pa, tt = 200., 148., 52., 4., 11.8, np.radians(16), 7.07; hb, ht = 6.6, 6.6
f = plt.figure(figsize=(16.5, 10.2)); A = f.add_axes([.01, .09, .60, .84]); B = f.add_axes([.62, .27, .37, .64])
def P(ax, q, fc, z=1, lw=1.1, **k): ax.add_patch(Polygon(q, closed=True, fc=fc, ec=INK, lw=lw, zorder=z, **k))
def loc(c, t, r): return np.array([np.sin(c), np.cos(c)])*r + np.array([np.cos(c), -np.sin(c)])*t
def dim(ax, p, q, txt, off=(0, 0), rot=0, ha="center", fs=10.5, ext=None):
    p, q = np.array(p, float), np.array(q, float)
    if ext is not None:
        for s, e in ((p, ext[0]), (q, ext[1])): ax.plot([s[0], e[0]], [s[1], e[1]], color=MUT, lw=.6, zorder=8)
    ax.annotate("", p, q, arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=.8, shrinkA=0, shrinkB=0, mutation_scale=9), zorder=9)
    m = (p+q)/2 + np.array(off); ax.text(*m, txt, rotation=rot, ha=ha, va="center", fontsize=fs, color=INK, zorder=10, bbox=dict(fc="white", ec="none", pad=1))
def num(ax, s, xy, xt): ax.annotate(s, xy, xt, fontsize=11, ha="center", va="center", color=INK, zorder=12, arrowprops=dict(arrowstyle="-", color=MUT, lw=.8), bbox=dict(boxstyle="circle,pad=.22", fc="white", ec=MUT, lw=.9))
# --- longitudinal section
half = 46.; crest = r2 - L/2; q = np.linspace(-np.arcsin(half/crest), np.arcsin(half/crest), 120); low = np.c_[crest*np.sin(q), crest*np.cos(q)]; up = np.c_[low[:, 0], 2*a - low[:, 1]]
P(A, np.r_[low, up[::-1]], ST, 2)
for s in (-1, 1): A.plot([s*46, s*33], [a+38.7, a+57.5], color=BLU, lw=1.2, ls=(0, (3, 2)), zorder=6)
wq = np.linspace(-np.radians(33), np.radians(33), 200); base = r2 - hb; ho = lambda r: tt/2 - (r - r2)*np.tan(pa); gw = D/np.cos(pa)
for c in np.radians([-13.5, -4.5, 4.5, 13.5]):
    if abs(np.degrees(c)) < 16:
        g = lambda r: ho(r) + gw; e = r2 + ht + .7; P(A, [loc(c, -g(crest-.5), crest-.5), loc(c, -g(e), e), loc(c, g(e), e), loc(c, g(crest-.5), crest-.5)], "white", 3, 0); [A.plot(*np.c_[loc(c, s*g(crest), crest), loc(c, s*g(e), e)], color=INK, lw=1, zorder=3) for s in (-1, 1)]; A.plot(*np.c_[loc(c, -g(e), e), loc(c, g(e), e)], color=INK, lw=1, zorder=3)
prof = []
for c in np.radians(np.arange(-31.5, 32, 9)): prof += [loc(c, -ho(base), base), loc(c, -ho(r2+ht), r2+ht), loc(c, ho(r2+ht), r2+ht), loc(c, ho(base), base)]
wb = np.linspace(np.radians(33.5), -np.radians(33.5), 80); P(A, np.r_[prof, np.c_[100*np.sin(wb), 100*np.cos(wb)]], WH, 4)
for c in np.radians([-13.5, -4.5, 4.5, 13.5]):
    for s, col in ((-1, ORG), (1, BLU)):
        u, n = np.array([-s*np.sin(pa), np.cos(pa)]), np.array([np.cos(pa), s*np.sin(pa)]); m = np.array([s*(tt/2 + gw/2), 0]); P(A, [loc(c, *(np.array([0, r2]) + m + u*i*L/2 + n*j*D/2)) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], col, 5, .8)
for s in (-1, 1):
    x0, x1 = sorted((s*half, s*(half+14))); P(A, [(x0, a-49), (x1, a-49), (x1, a+49), (x0, a+49)], CAP, 2)
    for y in (-1, 1):
        ys = lambda u, v: (a + y*u, a + y*v)
        x0, x1 = sorted((s*(half+14), s*(half+24))); u, v = ys(22.5, 49); P(A, [(x0, u), (x1, u), (x1, v), (x0, v)], BUS, 3); x0, x1 = sorted((s*(half+24), s*(half+54))); u, v = ys(22.5, 30); P(A, [(x0, u), (x1, u), (x1, v), (x0, v)], BUS, 3)
P(A, [(-half-66, a-22.5), (half+80, a-22.5), (half+80, a+22.5), (-half-66, a+22.5)], ST, 2.5, 1.1); A.add_patch(Rectangle((-half+.6, a-22), 2*half-1.2, 44, fc=ST, ec="none", zorder=2.6))
A.add_patch(Rectangle((-half, a+26.5), 2*half, 12.2, fc="white", ec=INK, lw=1, zorder=4)); [A.add_patch(Circle((x, a+32.6), 2, fc=BLU, ec=INK, lw=.5, zorder=5)) for x in np.arange(-half+2.4, half-1, 4.05)]
A.axhline(a, color=MUT, lw=.7, ls=(0, (10, 3, 2, 3)), zorder=7); A.plot(r2*np.sin(wq), r2*np.cos(wq), color=MUT, lw=.8, ls=(0, (10, 3, 2, 3)), zorder=7)
A.plot([0, 0], [92, 274], color=MUT, lw=.6, ls=(0, (10, 3, 2, 3)), zorder=7)
dim(A, (-half, 282), (half, 282), "웜 몸통 92", ext=((-half, 266), (half, 266))); dim(A, (half, 282), (half+14, 282), "14", off=(0, 0), ext=((half, 266), (half+14, 250)))
dim(A, (-half-14, 297), (half+14, 297), "120 (캡 포함)", ext=((-half-14, 250), (half+14, 250)))
dim(A, (-122, a-22.5), (-122, a+22.5), "Ø45", off=(0, 0), ext=((-half-66, a-22.5), (-half-66, a+22.5)))
dim(A, (136, a-49), (136, a+49), "Ø98 이하", ext=((half+24, a-49), (half+24, a+49))); dim(A, (24, a), (24, r2+.0), "", ); A.text(27, 176, "목 피치 반경 52", fontsize=10.5, zorder=12, bbox=dict(fc="white", ec="none", pad=1));
for s, t in (("1", ((-30, 236), (-36, 252))), ("2", ((14, 112), (28, 106))), ("3", ((half+7, 240), (half+26, 268))), ("4", ((half+20, 240), (half+50, 258))), ("5", ((loc(np.radians(4.5), -6, 148)), (-7, 122))), ("6", ((loc(np.radians(4.5), 6, 148)), (24, 126))), ("7", ((20, a+32.6), (10, 250)))): num(A, s, *t)
A.set_xlim(-130, 146); A.set_ylim(90, 304); A.set_aspect("equal"); A.axis("off"); A.set_title("웜 축을 지나는 단면", fontsize=13, loc="left", x=.02)
# --- cross-section at the throat
B.add_patch(Circle((0, 0), r1+L/2, fc="#f4f6f8", ec=INK, lw=1.1)); B.add_patch(Circle((0, 0), 44.7, fc=ST, ec=INK, lw=1.1)); hh = np.radians(28)
qq = np.linspace(-hh, hh, 60); ri, ro = 45.4, 58.6; P(B, np.r_[np.c_[ri*np.sin(qq), -ri*np.cos(qq)], [[28, -52-20], [28, -100], [-28, -100], [-28, -72]]], WH, 3)
n = 78
for k in range(n):
    t = -np.pi/2 + (k+.5)*2*np.pi/n; c, e = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)]); on = abs((t + np.pi/2 + np.pi) % (2*np.pi) - np.pi) < hh; P(B, [c*(r1+i*L/2) + e*j*D/2*.98 for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], ORG if on else "#fbd3bd", 4, .5)
B.add_patch(Wedge((0, 0), 66, -90+33, 270-33, width=6.5, fc="#eef1f4", ec=INK, lw=1, zorder=2))
for k, col in enumerate((BLU, ORG, BLU, ORG)):
    t = np.radians(45 + 90*k); c, e = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)]); P(B, [c*u + e*v for u, v in ((26.5, -2.1), (38.7, -2.1), (38.7, 2.1), (26.5, 2.1))], "white", 5); P(B, [c*(32.6+i*L/2) + e*j*1.98 for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], col, 6, .5)
B.add_patch(Circle((0, 0), 22.5, fc="none", ec=MUT, lw=.9, ls="--", zorder=5)); B.plot(0, 0, "+", color=INK, ms=12, zorder=7)
dim(B, (-28, -106), (28, -106), "휠 폭 56", ext=((-28, -100), (28, -100))); th = np.radians(28); [B.plot([0, 72*np.sin(s*th)], [0, -72*np.cos(th)], color=MUT, lw=.6, ls=(0, (6, 3)), zorder=8) for s in (-1, 1)]; B.text(0, -30, "±28°", ha="center", fontsize=10.5, zorder=9, bbox=dict(fc=ST, ec="none", pad=1))
dim(B, (-78, -57.9), (-78, 57.9), "목 바깥지름 Ø115.8", rot=90, ext=((0, -57.9), (0, 57.9))); num(B, "8", (46, 46), (62, 58)); num(B, "7", (24, 24), (8, 12)); num(B, "2", (12, -86), (44, -84)); num(B, "5", (20, -48), (54, -58)); B.text(-24.5, 0, "Ø45", fontsize=10, ha="left", va="center", color=MUT, zorder=9)
B.set_xlim(-86, 76); B.set_ylim(-112, 72); B.set_aspect("equal"); B.axis("off"); B.set_title("웜 목에서 자른 단면", fontsize=13, loc="left", x=.05)
f.text(.02, .965, "롤러 순환 장구형 웜 첫 시제품: 휠 바깥지름 320 mm, 속도비 20:1", fontsize=16)
f.text(.64, .165, "1 웜 (2줄, 한 몸)     2 휠 (이 40개, 한 몸)     3 끝단 캡     4 턱 부싱\n5 롤러 줄 A     6 롤러 줄 B     7 회수로 4개 (4.2 × 12.2 mm)     8 덮개", fontsize=11, linespacing=1.9)
f.text(.64, .105, "이 두께: 피치에서 7.07, 끝 3.3 mm / 경사각 16° / 감김각 ±15°\n롤러: 지름 4 mm, 길이 11.8 mm / 휠 피치 반경 148 mm, 중심거리 200 ± 0.005 mm", fontsize=11, linespacing=1.9)
f.text(.02, .025, "단위 mm. 파란 점선: 롤러가 홈에서 회수로로 내려가는 길. 끝단 캡과 턱은 휠의 이에 닿지 않도록 Ø98을 넘지 않는다.\n부싱, 캡, 축 지름, 덮개, 휠 안지름과 폭은 가정한 값이다. 이와 홈의 정확한 면은 함께 둔 점 파일을 따른다. 하우징과 볼트는 그리지 않았다.", fontsize=10.5, color=MUT, linespacing=1.7)
f.savefig("../../figures/fig9_prototype.png", dpi=150)
