"""Usage: python fig_tilt.py ko <font with Hangul.ttf> | en
Why a fixed tooth cannot touch evenly: flank shape that the roller row asks for at three wheel positions (from check3d.py)."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from check3d import prof, z, pa
ko = sys.argv[1] == "ko"
if ko:
    f_ = [f.name for f in fm.fontManager.ttflist if any(k in f.name for k in ("Nanum", "Noto Sans CJK", "Noto Sans KR", "Malgun", "Baekmuk", "UnDotum"))]
    if len(sys.argv) > 2: fm.fontManager.addfont(sys.argv[2]); f_ = [fm.FontProperties(fname=sys.argv[2]).get_name()]
    plt.rcParams["font.family"] = f_[:1]
plt.rcParams["axes.unicode_minus"] = False
t = lambda a, b: a if ko else b; INK, MUTE, GRID = "#191919", "#666666", "#e3e3e3"
f, A = plt.subplots(figsize=(8.4, 4.8))
for k, c, lab in ((-15, "#f47230", t("이가 웜 끝으로 들어올 때", "tooth entering")), (0, "#00a07f", t("이가 한가운데 있을 때", "tooth at the throat")), (15, "#257de0", t("이가 웜 끝으로 나갈 때", "tooth leaving"))):
    y = prof(np.radians(k))*np.cos(pa); y = y - y[17]; y0 = prof(0.)*np.cos(pa); y = y - (y0 - y0[17]); A.plot(z, y, color=c, lw=2.2, label=f"{lab} ({k:+d}°)" if k else f"{lab} (0°)")
A.set_xlabel(t("이의 폭 방향 위치, mm (웜을 감싸는 방향)", "position across the tooth, around the worm, mm")); A.set_ylabel(t("한가운데 있을 때의 옆면과 다른 정도, mm", "difference from the flank needed at the throat, mm"))
A.set_title(t("같은 이인데, 휠이 돌면 필요한 옆면의 모양이 달라진다", "The same tooth needs a different flank as the wheel turns"), fontsize=12, loc="left", color=INK)
A.grid(color=GRID, lw=.7); A.set_axisbelow(True); [A.spines[s].set_visible(False) for s in ("top", "right")]; A.legend(frameon=False, fontsize=10); A.tick_params(colors=MUTE)
f.tight_layout(); f.savefig(f"fig8_tilt_{'ko' if ko else 'en'}.png", dpi=150)
