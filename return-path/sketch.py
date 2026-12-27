# schematic axial half sections (worm axis = x). wheel outside radius 160, centre distance 200
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import sys; fm.fontManager.addfont(sys.argv[1]); plt.rcParams['font.family']=fm.FontProperties(fname=sys.argv[1]).get_name(); plt.rcParams['axes.unicode_minus']=False  # argv[1]: Korean font file
tip=lambda x:200-np.sqrt(160**2-x**2)
for x in (46,54,60,75,90): print('x',x,'wheel tip reaches worm radius',tip(x).round(1))
fig,ax=plt.subplots(1,2,figsize=(15,7.2)); W,S,R,H='#c9d2da','#8f9ba6','#2a78d6','#e3a13a'
def base(a,t):
    x=np.linspace(-46,46,200); top=200-np.sqrt(140.5**2-x**2)-.6; a.set_title(t,fontsize=16,pad=10); return x,top
def rollers(a,n=9):
    for q in np.radians(np.linspace(-15,15,n)):
        c=np.array([148*np.sin(q),200-148*np.cos(q)]); u=np.array([np.sin(q),-np.cos(q)])*5.9; a.plot(*zip(c-u,c+u),color=R,lw=7,solid_capstyle='butt')
a=ax[0]; x,top=base(a,'바깥 순환: 고정된 덮개 속으로 돌아옴')
a.fill_between(x,22.5,200-np.sqrt(155.8**2-x**2),color=W); a.fill_between([-46,46],0,22.5,color=W)
rollers(a)
for s in(-1,1):
    a.add_patch(plt.Rectangle((s*46-(16 if s<0 else 0),0),16,62,color=W)); a.plot([s*54]*2,[52,63.8],color=R,lw=7,solid_capstyle='butt')
    a.annotate('',(s*54,84),(s*54,66),arrowprops=dict(arrowstyle='<->',color=R,lw=2.5))
a.add_patch(plt.Rectangle((-66,76),132,24,color=H,alpha=.55)); 
for v in np.linspace(-54,54,20): a.plot([v,v],[82,93.8],color=R,lw=4,solid_capstyle='butt')
xx=np.linspace(-66,66,200); [a.plot(v,tip(v),'r--',lw=2.5) for v in (np.linspace(-66,-46,40),np.linspace(46,66,40))]; a.text(0,30,'웜 (통짜, 속 구멍 없음)',ha='center',fontsize=13); a.text(0,104,'고정 덮개 안의 회수로',ha='center',fontsize=13)
a.text(0,8,'빨간 점선: 휠 이 끝이 닿는 선\n양 끝의 롤러와 부딪혀서 웜이 더 길어져야 함',ha='center',va='center',fontsize=13,color='#b01e1e')
a=ax[1]; x,top=base(a,'축 분리형: 축과 웜 사이로 돌아옴')
a.fill_between(x,38.7,200-np.sqrt(155.8**2-x**2),color=W); a.add_patch(plt.Rectangle((-62,0),124,26.5,color=S)); rollers(a)
for v in np.linspace(-40,40,18): a.plot([v,v],[26.7,38.5],color=R,lw=4,solid_capstyle='butt')
for s in(-1,1): a.add_patch(plt.Rectangle((s*46-(12 if s<0 else 0),26.5),12,24,color=H,alpha=.8)); a.text(s*52,54,'끝 마개',ha='center',fontsize=12)
a.text(0,12,'축 (따로 만든 부품)',ha='center',fontsize=13); a.text(0,78,'웜 속을 뚫어 회수 홈을 안쪽에서 가공,\n방향을 바꾸는 길은 끝면에서 가공',ha='center',fontsize=13)
for a in ax: a.set_xlim(-72,72); a.set_ylim(-3,112); a.set_aspect('equal'); a.axis('off')
fig.text(.5,.02,'개념 단면 (웜 축 위쪽 절반, 크기는 320 mm 시제품 기준, 배치는 어림)',ha='center',fontsize=12); fig.savefig('return_types.png',dpi=95,bbox_inches='tight')
