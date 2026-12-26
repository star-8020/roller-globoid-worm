"""All drawings and charts, generated from the same geometry as the calculation."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Wedge, Polygon, FancyArrowPatch
from geometry import Pair, frame, worm_mid_surface, height, normal_factor

BLUE, ORANGE, AQUA, INK, MUTE, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e3e3e3"
STEEL, STEEL2, HATCH = "#eef1f4", "#d9e0e7", "#aab4be"
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": MUTE, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": MUTE, "ytick.color": MUTE, "savefig.dpi": 170,
                     "axes.spines.top": False, "axes.spines.right": False})

# worked example (mm)
P = Pair(a=100., r1_ratio=.25, ratio=20., wrap=np.radians(20), pa=0., carrier="shoe")
DW, L, TONGUE, OUT, IN = 3.0, 3.0, 8.0, 2.2, 2.6    # OUT/IN: groove above / below pitch line
GW = TONGUE + 2 * DW


def call(ax, txt, xy, xt, **k):
    ax.annotate(txt, xy, xt, fontsize=9.5, color=INK, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color=MUTE, lw=.8), bbox=dict(boxstyle="circle,pad=.18", fc="white", ec=MUTE, lw=.8), **k)


def axial_section(ax, numerals=True):
    a, r2 = P.a, P.r2
    pitch = 2 * np.pi / 20
    thm = np.radians(29)
    q = np.linspace(-thm, thm, 400)
    x, yl = r2 * np.sin(q), r2 * np.cos(q)
    ax.add_patch(Polygon(np.r_[np.c_[x, yl - OUT], np.c_[x[::-1], np.full_like(x, a + 8.)]], fc=STEEL2, ec="none"))
    # grooves at every thread crossing (one side of the worm)
    cs = [k * pitch for k in (-1, 0, 1)]
    land = np.ones_like(x, bool)
    for c in cs: land &= np.abs(x - r2 * np.sin(c)) > GW / 2
    ax.plot(np.where(land, x, np.nan), yl - OUT, color=INK, lw=1)
    for c in cs:                                             # fork arms, behind the shoes
        d = np.array([np.sin(c), np.cos(c)]); t = np.array([np.cos(c), -np.sin(c)])
        ax.add_patch(Polygon([d * 62 - t * 2.6, d * 62 + t * 2.6, d * (r2 + 2.4) + t * 2.6, d * (r2 + 2.4) - t * 2.6],
                             fc=STEEL, ec=INK, lw=.9, ls="--", zorder=4, alpha=.9))
    for c in cs:
        cx, cy = r2 * np.sin(c), r2 * np.cos(c)
        ax.add_patch(Rectangle((cx - GW / 2, cy - OUT - 4), GW, OUT + IN + 4, fc="white", ec="none", zorder=1.5))
        ax.plot([cx - GW/2, cx - GW/2, cx + GW/2, cx + GW/2], [cy - OUT + .1, cy + IN, cy + IN, cy - OUT + .1], color=INK, lw=1, zorder=2)
        for s in (-1, 1):
            ax.add_patch(Rectangle((cx + s * (TONGUE / 2 + DW / 2) - DW / 2, cy - L / 2), DW, L, fc=ORANGE, ec=INK, lw=.7, zorder=5))
        ax.add_patch(Rectangle((cx - TONGUE / 2, cy - 9), TONGUE, 9 + IN - .8, fc=BLUE, alpha=.35, ec=INK, lw=1, zorder=5))
        ax.add_patch(Circle((cx, cy), 1.5, fc="white", ec=INK, lw=1, zorder=6)); ax.plot(cx, cy, "+", color=INK, ms=7, zorder=7)
    # wheel
    w = np.linspace(-thm, thm, 200); rw = r2 - 5.5
    ax.fill_between(rw * np.sin(w), rw * np.cos(w), 52, fc=STEEL, ec="none", zorder=1.6)
    ax.plot(rw * np.sin(w), rw * np.cos(w), color=INK, lw=1, zorder=1.7)
    for c in cs:
        for s in (-1, 1):
            d = np.array([np.sin(c), np.cos(c)]); t = np.array([np.cos(c), -np.sin(c)])
            pts = [d * (rw - 1) + s * t * 6.2, d * (rw - 1) + s * t * 8.0, d * (rw + 2.2) + s * t * 7.4, d * (rw + 2.2) + s * t * 6.4]
            ax.add_patch(Polygon(pts, fc=STEEL, ec=INK, lw=.8, zorder=3))
        ax.plot([0, 90 * np.sin(c)], [52 if c == 0 else 52, 52], alpha=0)
        ax.plot([55 * np.sin(c), 72 * np.sin(c)], [55 * np.cos(c), 72 * np.cos(c)], color=MUTE, lw=.7, ls=(0, (6, 3, 1, 3)))
    ax.plot(x, yl, color=MUTE, lw=.7, ls=(0, (6, 3, 1, 3)))
    ax.axhline(a, color=MUTE, lw=.7, ls=(0, (6, 3, 1, 3)))
    # return duct in the worm core
    ax.add_patch(Rectangle((-33, 83.2 + .5), 66, 3.6, fc="white", ec=INK, lw=1))
    for u in np.arange(-31, 32, 3.35):
        ax.add_patch(Circle((u, 85.5), 1.5, fc=ORANGE, ec=INK, lw=.6))
    ax.set_aspect("equal"); ax.set_xlim(-46, 46); ax.set_ylim(51, 108); ax.axis("off")
    if numerals:
        cx, cy = 0, r2
        call(ax, "1", (-36, 97), (-43, 104)); call(ax, "2", (-14, 60), (-24, 55))
        call(ax, "3", (0, 70), (9, 62)); call(ax, "4", (cx + 5.5, cy), (14, 68))
        call(ax, "5", (-GW/2, cy + 1.5), (-13.5, 81)); call(ax, "6", (12, 85.5), (20, 92))
        call(ax, "7", (0, 75), (-13, 68)); call(ax, "14", (23.2 + .9, 71.3 - 6.5), (34, 60)); call(ax, "11", (rw * np.sin(.12) + .2, rw * np.cos(.12) + .3), (17.5, 57))
        ax.text(38, 101.2, "worm axis", fontsize=8.5, color=MUTE, ha="center")
        ax.annotate("", (44, 100), (44, 75), arrowprops=dict(arrowstyle="<->", color=MUTE, lw=.8)); ax.text(44.5, 88, "r1", fontsize=9)


def cross_section(ax):
    r1 = P.r1; pad = np.radians(20)
    ax.add_patch(Circle((0, 0), r1 + OUT, fc=STEEL2, ec=INK, lw=1, ls="--"))
    ax.add_patch(Circle((0, 0), r1 - IN, fc=STEEL2, ec=INK, lw=1))
    ax.add_patch(Wedge((0, 0), r1 + OUT, 0, 360, width=OUT + IN, fc="white", ec=INK, lw=.8))
    q = np.linspace(-pad, pad, 40)
    pts = np.r_[np.c_[(r1 - IN + .8) * np.sin(q), -(r1 - IN + .8) * np.cos(q)], [[8.5, -35], [-8.5, -35]]]
    ax.add_patch(Polygon(pts, fc=BLUE, alpha=.35, ec=INK, lw=1))
    b = 1.06 * DW / r1
    n = int(2 * np.pi / b)
    for k in range(n):
        t = -np.pi / 2 + (k + .5) * 2 * np.pi / n
        c = np.array([np.cos(t), np.sin(t)]); e = np.array([-c[1], c[0]])
        inpad = abs(((t + np.pi / 2 + np.pi) % (2 * np.pi)) - np.pi) < pad
        pts = [c * (r1 + s * L / 2) + e * u * DW / 2 for s, u in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        ax.add_patch(Polygon(pts, fc=ORANGE if inpad else "#fbd3bd", ec=INK, lw=.6))
    ax.add_patch(Wedge((0, 0), r1 + OUT + 3.0, -90 + 39, 270 - 39, width=2.6, fc=STEEL, ec=INK, lw=.9))
    ax.plot([-15.5, 15.5], [-r1, -r1], color=INK, lw=3, solid_capstyle="butt", zorder=6)
    for sg in (-1, 1): ax.add_patch(Rectangle((sg * 14 - 1.6, -40), 3.2, 17.5, fc=STEEL, ec=INK, lw=.9, zorder=7))
    ax.plot([0, 0], [-41, -20.5], color=INK, lw=.9, ls=(0, (6, 3, 1, 3)), zorder=8)
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((sgn * 11 - 1.8, 9 - 1.8), 3.6, 3.6, fc="white", ec=INK, lw=.9))
        ax.add_patch(Rectangle((sgn * 11 - 1.5, 9 - 1.5), 3, 3, fc=ORANGE, ec=INK, lw=.6))
    ax.plot(0, 0, "+", color=INK, ms=9)
    ax.set_aspect("equal"); ax.set_xlim(-37, 37); ax.set_ylim(-43, 34); ax.axis("off")
    call(ax, "1", (-9, -5), (0, -9)); call(ax, "3", (5, -32), (5, -40)); call(ax, "4", (8, -23.8), (25, -34)); call(ax, "7", (-11, -25), (-26, -33)); call(ax, "14", (14, -37), (24, -40))
    call(ax, "4", (-24.6, 3), (-34, 9)); call(ax, "6", (11, 9), (3, 15)); call(ax, "8", (22, 19.5), (30, 27)); call(ax, "9", (0, -39.5), (-7, -40))
    ax.text(0, 31.5, "solid orange: inside the shoe arc   pale: unloaded, held by cover 8", fontsize=8.3, color=MUTE, ha="center")


def fig_assembly():
    f, ax = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw=dict(width_ratios=[1.5, 1]))
    axial_section(ax[0]); cross_section(ax[1])
    ax[0].set_title("Fig. 6a  Variant with pivoted shoes: section through the worm axis", fontsize=10.5, loc="left")
    ax[1].set_title("Fig. 6b  Section across the worm", fontsize=10.5, loc="left")
    f.text(.5, .01, "1 hourglass worm   2 wheel   3 pivoted shoe (keeps its orientation, does not turn with the wheel)   4 rollers, one row per flank   "
           "5 worm groove\n6 return duct   7 pivot parallel to the wheel axis   8 stationary cover   9 swivel axis along the wheel radius   11 swing stop   14 fork arm of the wheel, outside the worm", ha="center", fontsize=8.8, color=INK)
    f.tight_layout(rect=(0, .07, 1, .98)); f.savefig("../figures/fig6_shoe_assembly.png"); plt.close(f)


def helix(th, r_off=0., side=0.):
    X = worm_mid_surface(P, th, np.full_like(th, r_off), np.zeros_like(th))
    X = X.copy(); X[:, 0] += side; X[:, 1] -= P.a
    return X


def fig_circuit():
    f = plt.figure(figsize=(9.5, 5.8)); ax = f.add_subplot(111, projection="3d")
    W = (6 * np.pi - 2.2) / 40        # makes both turn-rounds alike
    th = np.linspace(-W, W, 900)
    y = np.linspace(OUT, OUT, 1)
    q = np.linspace(-W, W, 60); p = np.linspace(0, 2 * np.pi, 72)
    Q, PH = np.meshgrid(q, p); rr = P.rho(Q) - 3.2
    ax.plot_surface(P.r2 * np.sin(Q), rr * np.cos(PH), rr * np.sin(PH), color=STEEL2, alpha=.35, lw=0, zorder=0)
    H = helix(th, 0., TONGUE / 2 + DW / 2)
    ax.plot(*H.T, color=ORANGE, lw=5, solid_capstyle="round", zorder=5)
    # turn-round and duct: smooth curve from groove end to duct
    A, B = H[-1], H[0]
    rd = 14.0; angA = np.arctan2(A[2], A[1]); dA = H[-1] - H[-2]; dA /= np.linalg.norm(dA)
    dB = H[1] - H[0]; dB /= np.linalg.norm(dB)
    sg = np.sign(H[-2, 1] * H[-1, 2] - H[-2, 2] * H[-1, 1]); angB = np.arctan2(B[2], B[1])
    ang = angA + sg * ((sg * (angB - angA)) % (2 * np.pi)) / 2
    D1 = np.array([34., rd * np.cos(ang), rd * np.sin(ang)]); D2 = D1 * [-1, 1, 1]
    def bez(p0, p1, p2, p3):
        t = np.linspace(0, 1, 60)[:, None]; return (1-t)**3*p0 + 3*(1-t)**2*t*p1 + 3*(1-t)*t**2*p2 + t**3*p3
    c1 = bez(A, A + 12 * dA, D1 + [12, 0, 0], D1); c2 = bez(D2, D2 - [12, 0, 0], B - 12 * dB, B)
    ax.plot(*c1.T, color=AQUA, lw=5); ax.plot(*c2.T, color=AQUA, lw=5)
    ax.plot(*np.c_[D1, D2], color=BLUE, lw=5)
    ax.set_box_aspect((90, 62, 62)); ax.set_axis_off(); ax.view_init(18, -72); ax.dist = 7
    from matplotlib.lines import Line2D
    f.legend(handles=[Line2D([], [], color=c, lw=5, label=t) for c, t in ((ORANGE, "4a  rollers in the worm groove"), (AQUA, "9  turn-round in the end cap"), (BLUE, "6  return hole in the worm core"))],
             loc="lower center", ncol=3, frameon=False, fontsize=9)
    f.text(.02, .95, "Fig. 2  One closed roller circuit (the second flank has its own)", fontsize=10.5)
    ax.set_position([-.12, -.08, 1.24, 1.16]); f.savefig("../figures/fig2_circuit.png"); plt.close(f)


def fig_gap():
    f, ax = plt.subplots(1, 2, figsize=(11.5, 4.4), sharey=True)
    s = np.linspace(-8.5, 8.5, 121)
    ths = np.radians(np.linspace(-20, 20, 41))
    cols = ["#0b3a75", "#257de0", "#8fbdf0"]
    for A, p, ttl in ((ax[0], Pair(ratio=20), "One-piece tapered tooth, simple flank"), (ax[1], P, "Pivoted shoe (two pivots)")):
        T = height(p, 0., s[None], ths[:, None]) * normal_factor(p, ths)[:, None]
        if p.carrier == "shoe":
            V = np.stack([np.ones_like(s), s], 1); T = T - (T @ np.linalg.pinv(V).T) @ V.T
        G = T - T.min(0); G = 1e3 * (G - G.min(1, keepdims=True))
        for k, c, lab in ((0, cols[0], "-20°"), (20, cols[1], "0°"), (40, cols[2], "+20°")):
            A.plot(s, G[k], color=c, lw=2, label=f"wheel angle {lab}")
        A.axhspan(0, 9, color=ORANGE, alpha=.25, lw=0)
        A.set_title(ttl, fontsize=10.5, loc="left"); A.grid(color=GRID, lw=.7); A.set_xlabel("position across the tooth, along the roller path, mm")
        A.set_ylim(0, 120)
    ax[0].set_ylabel("gap left between roller and raceway, µm")
    ax[1].text(-8.3, 11.5, "elastic approach of a roller, about 9 µm", fontsize=8.8, color=INK)
    ax[1].legend(frameon=False, loc="upper right", fontsize=9)
    f.suptitle("Fig. 3  Only rollers inside the orange band carry load (a = 100, ratio 20, wrap ±20°)", fontsize=11, x=.01, ha="left")
    f.tight_layout(); f.savefig("../figures/fig3_gap.png"); plt.close(f)


def fig_capacity():
    """Wheel torque at working pressure; numbers written by results.py (capacity.csv)."""
    v = {r["design"]: float(r["T2"]) for r in csv.DictReader(open("capacity.csv"))}
    f, A = plt.subplots(figsize=(8, 4.2)); w = .26
    for k, (key, lab, c) in enumerate((("B", "balls, one-piece teeth", AQUA), ("R", "rollers, one-piece teeth", BLUE), ("S", "rollers, pivoted shoes", ORANGE))):
        y = [v[f"{key}{i}"] for i in (20, 40)]; x = np.arange(2) + (k - 1) * (w + .02)
        A.bar(x, y, w, color=c, label=lab)
        for p, q in zip(x, y): A.text(p, q + 9, f"{q:.0f}", ha="center", fontsize=9)
    A.set_xticks((0, 1), ("ratio 20", "ratio 40")); A.set_ylabel("wheel torque, N·m"); A.grid(axis="y", color=GRID, lw=.7); A.set_axisbelow(True)
    A.legend(frameon=False, loc="upper left", fontsize=9); A.set_ylim(0, 1.18 * v["S40"])
    A.set_title("Fig. 4  Torque at 2000 MPa roller / 2100 MPa ball pressure (centre distance 100 mm)", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig("../figures/fig4_capacity.png"); plt.close(f)


def fig_onepiece():
    """Ratio 40 example: z2 = 40, roller 2 x 6 mm, flank angle 15 deg."""
    D, Lr, pa, r2, a, tt = 2., 6., np.radians(15), 75., 100., 4.0
    h = Lr / 2 + .5; tn = np.tan(pa)
    f, ax = plt.subplots(1, 2, figsize=(13, 6), gridspec_kw=dict(width_ratios=[1.45, 1])); A = ax[0]
    A.set_title("Fig. 1a  Section through the worm axis, wheel mid-plane", fontsize=10.5, loc="left")
    W = np.radians(17.5); q = np.linspace(-W, W, 300)
    A.add_patch(Polygon(np.r_[np.c_[r2*np.sin(q), r2*np.cos(q) - h], [[r2*np.sin(W), 103], [-r2*np.sin(W), 103]]], fc=STEEL2, ec=INK, lw=1))
    base = r2 - h - .8; w = np.linspace(-np.radians(24), np.radians(24), 200)
    def loc(c, t, r): return np.array([np.sin(c), np.cos(c)]) * r + np.array([np.cos(c), -np.sin(c)]) * t
    gw = D / np.cos(pa)
    for c in np.radians([-9, 0, 9]):          # grooves
        half = lambda r: tt/2 - (r - r2)*tn + gw
        A.add_patch(Polygon([loc(c, -half(r2-h-1.2), r2-h-1.2), loc(c, -half(r2+h+.3), r2+h+.3), loc(c, half(r2+h+.3), r2+h+.3), loc(c, half(r2-h-1.2), r2-h-1.2)], fc="white", ec="none"))
        for s_ in (-1, 1): A.plot(*np.c_[loc(c, s_*half(r2-h), r2-h), loc(c, s_*half(r2+h+.3), r2+h+.3)], color=INK, lw=1)
        A.plot(*np.c_[loc(c, -half(r2+h+.3), r2+h+.3), loc(c, half(r2+h+.3), r2+h+.3)], color=INK, lw=1)
    A.add_patch(Polygon(np.r_[np.c_[base*np.sin(w), base*np.cos(w)], [[base*np.sin(w[-1]), 58], [base*np.sin(w[0]), 58]]], fc="#cfe0f6", ec="none"))
    prof = []
    for c in np.radians([-18, -9, 0, 9, 18]):  # teeth, one piece with the wheel
        half = lambda r: tt/2 - (r - r2)*tn
        prof += [loc(c, -half(base), base), loc(c, -half(r2+h), r2+h), loc(c, half(r2+h), r2+h), loc(c, half(base), base)]
        A.add_patch(Polygon(prof[-4:], fc="#cfe0f6", ec="none"))
    P_ = np.array([[base*np.sin(w[0]), base*np.cos(w[0])], *prof, [base*np.sin(w[-1]), base*np.cos(w[-1])]]); A.plot(*P_.T, color=INK, lw=1.2)
    for c in np.radians([-9, 0, 9]):
        for s_ in (-1, 1):
            cen = lambda r: s_*(tt/2 - (r - r2)*tn + gw/2); u = np.array([-s_*np.sin(pa), np.cos(pa)]); n = np.array([np.cos(pa), s_*np.sin(pa)])
            pts = [np.array([cen(r2), 0]) + u*i*Lr/2 + n*j*D/2 for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            A.add_patch(Polygon([loc(c, x_, r2 + y_) for x_, y_ in pts], fc=ORANGE, ec=INK, lw=.8, zorder=5))
            e = [np.array([cen(r2), 0]) + u*i*(Lr/2 + 1) for i in (-1, 1)]; A.plot(*np.c_[loc(c, e[0][0], r2+e[0][1]), loc(c, e[1][0], r2+e[1][1])], color=INK, lw=.6, ls=(0, (6, 2, 1, 2)), zorder=6)
    A.add_patch(Rectangle((-r2*np.sin(W), 85.5), 2*r2*np.sin(W), 2.4, fc="white", ec=INK, lw=1))
    for u in np.arange(-21, 22, 2.12): A.add_patch(Circle((u, 86.7), 1., fc=ORANGE, ec=INK, lw=.5))
    A.axhline(a, color=MUTE, lw=.7, ls=(0, (6, 3, 1, 3))); A.plot(r2*np.sin(w), r2*np.cos(w), color=MUTE, lw=.6, ls=(0, (6, 3, 1, 3)))
    call(A, "1", (-19, 92), (-29, 96)); call(A, "2", (-10, 62), (-20, 60)); call(A, "3", (0, 71), (6, 63)); call(A, "4a", (-3.2, 76), (-6.2, 82.8)); call(A, "4b", (3.2, 76), (6.2, 82.8)); call(A, "6", (12, 86.7), (17, 93)); call(A, "5", (17.6, 78.5), (29, 82))
    A.text(24, 100.8, "worm axis", fontsize=8.5, color=MUTE); A.set_xlim(-33, 33); A.set_ylim(57, 104); A.set_aspect("equal"); A.axis("off")
    B = ax[1]; B.set_title("Fig. 1b  Section across the worm at the throat", fontsize=10.5, loc="left"); r1 = 25.
    B.add_patch(Circle((0, 0), r1 + h, fc="white", ec=INK, lw=1, ls="--")); B.add_patch(Circle((0, 0), r1 - h - .3, fc=STEEL2, ec=INK, lw=1))
    pad = np.radians(16); qq = np.linspace(-pad, pad, 40); ri = r1 - h
    B.add_patch(Polygon(np.r_[np.c_[ri*np.sin(qq), -ri*np.cos(qq)], [[9.5, -37], [-9.5, -37]]], fc="#cfe0f6", ec=INK, lw=1))
    n = int(2*np.pi*r1/(1.05*D))
    for k in range(n):
        t = -np.pi/2 + (k + .5)*2*np.pi/n; c = np.array([np.cos(t), np.sin(t)]); e = np.array([-c[1], c[0]]); on = abs(((t + np.pi/2 + np.pi) % (2*np.pi)) - np.pi) < pad
        B.add_patch(Polygon([c*(r1 + i*Lr/2) + e*j*D/2 for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], fc=ORANGE if on else "#fbd3bd", ec=INK, lw=.5))
    B.add_patch(Wedge((0, 0), r1 + h + 2.6, -90 + 24, 270 - 24, width=2.2, fc=STEEL, ec=INK, lw=.9))
    for sg in (-1, 1): B.add_patch(Circle((sg*11, 8), 3.35, fc="white", ec=INK, lw=.9)); B.add_patch(Rectangle((sg*11 - 1, 8 - 3), 2, 6, fc=ORANGE, ec=INK, lw=.6))
    B.plot(0, 0, "+", color=INK, ms=9); call(B, "1", (-7, -9), (-1, -7)); call(B, "3", (3, -33), (16, -37)); call(B, "4a", (-26, 3), (-37, 8)); call(B, "6", (11, 9), (1, 14)); call(B, "8", (22, 21), (32, 28)); call(B, "4a", (4, -26), (24, -31))
    B.text(0, 34.5, "solid: facing a tooth    pale: unloaded, held by cover 8", fontsize=8.3, color=MUTE, ha="center")
    B.set_xlim(-40, 38); B.set_ylim(-41, 37); B.set_aspect("equal"); B.axis("off")
    f.text(.5, .01, "1 hourglass worm, undivided   2 wheel   3 tapered tooth, one piece with the wheel   4a, 4b roller rows, one per flank, roller axis along the flank; one row slightly thicker (Fig. 5)\n5 worm groove   6 return hole, one per row   8 cover, may be part of the housing", ha="center", fontsize=8.8)
    f.tight_layout(rect=(0, .07, 1, .99)); f.savefig("../figures/fig1_one_piece.png"); plt.close(f)


def fig_oversize():
    """Main arrangement: one row a few um thicker. Curves from oversize.py (oversize.csv)."""
    v = [{k: float(x) for k, x in r.items()} for r in csv.DictReader(open("oversize.csv"))]
    f, ax = plt.subplots(1, 3, figsize=(13, 4.6), gridspec_kw=dict(width_ratios=[1.15, 1, 1])); A = ax[0]
    pa = np.radians(15); u0 = np.array([0., 1.]); D1, D2, Lr, tt, h = 2., 2.5, 6., 4., 3.5
    half = lambda y: tt/2 - y*np.tan(pa)
    A.add_patch(Rectangle((-9.5, -h - .2), 19, 2*h + 2.6, fc=STEEL2, ec="none"))
    L_, R_ = (lambda y: -half(y) - D1/np.cos(pa)), (lambda y: half(y) + D2/np.cos(pa))
    A.add_patch(Polygon([(L_(-h-.2), -h-.2), (L_(h+.4), h+.4), (R_(h+.4), h+.4), (R_(-h-.2), -h-.2)], fc="white", ec=INK, lw=1))
    A.add_patch(Rectangle((-9.5, -h - 3), 19, 2.8, fc="white", ec="none"))
    A.add_patch(Polygon([(-9.5, -h-2.6), (-9.5, -h-1), (-half(-h-1), -h-1), (-half(h), h), (half(h), h), (half(-h-1), -h-1), (9.5, -h-1), (9.5, -h-2.6)], fc="#cfe0f6", ec=INK, lw=1))
    for s_, D, c in ((-1, D1, ORANGE), (1, D2, BLUE)):
        u, n = np.array([-s_*np.sin(pa), np.cos(pa)]), np.array([np.cos(pa), s_*np.sin(pa)])
        m = np.array([s_*(tt/2 + D/2/np.cos(pa)), 0.])
        A.add_patch(Polygon([m + u*i*Lr/2 + n*j*D/2 for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], fc=c, ec=INK, lw=.8, zorder=5))
    for x0, x1 in ((-8.6, -4.6), (8.9, 5.1)): A.add_patch(FancyArrowPatch((x0, 2.6), (x1, 2.6), arrowstyle="-|>", mutation_scale=12, color=INK, lw=1.2, zorder=6))
    call(A, "1", (-6.5, 4.5), (-8.3, 4.6)); call(A, "3", (0, -1), (0, -5.2)); call(A, "4a", (-3.2, -1.5), (-7.6, -1.4)); call(A, "4b", (3.6, -1.5), (8, -1.4))
    A.text(0, 7.2, "4a: diameter D     4b: diameter D + a few µm (exaggerated)", ha="center", fontsize=8.8, color=MUTE)
    A.set_xlim(-10, 10); A.set_ylim(-6.6, 7.8); A.set_aspect("equal"); A.axis("off"); A.set_title("Fig. 5a  Each tooth is squeezed by its own two rows", fontsize=10.5, loc="left")
    for B, key, lab, tl in ((ax[1], "preload_N", "force between the two rows, N", "Fig. 5b  Preload"), (ax[2], "k_Nm_per_arcsec", "stiffness at the wheel, N·m per arcsec", "Fig. 5c  Stiffness of the mesh at zero load")):
        for z2, c, dv in ((40, BLUE, "ratio 40, rollers 2 × 6 mm"), (20, ORANGE, "ratio 20, rollers 3 × 9 mm")):
            r = [q for q in v if q["z2"] == z2]; B.plot([q["e"] for q in r], [q[key] for q in r], color=c, lw=2, marker="o", ms=6, mec="white", label=dv)
        B.grid(color=GRID, lw=.7); B.set_axisbelow(True); B.set_ylim(0); B.set_xlabel("extra diameter beyond zero backlash, µm"); B.set_ylabel(lab); B.set_title(tl, fontsize=10.5, loc="left"); B.legend(frameon=False, fontsize=8.8, loc="upper left")
    f.tight_layout(); f.savefig("../figures/fig5_oversize.png"); plt.close(f)


if __name__ == "__main__":
    fig_oversize(); fig_onepiece(); fig_circuit(); fig_gap(); fig_capacity(); fig_assembly()
