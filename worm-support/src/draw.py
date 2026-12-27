"""Section of the recommended support. Bearing sizes from the catalogue (ZARN4580-TV: d45 D80 H60 H1 42.5 C25 D1 70, B 11.5; NK45/20; AM45: 70 x 22). Housing, covers, shaft steps: ASM. python draw.py font.ttf"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Polygon, Circle, Rectangle
fm.fontManager.addfont(sys.argv[1]); plt.rcParams["font.family"]=fm.FontProperties(fname=sys.argv[1]).get_name(); plt.rcParams["axes.unicode_minus"]=False
INK,MUT,ST,WH,CAP,HO,BR,RO,NU="#191919","#5f5f5f","#d9e0e7","#cfe0f6","#e9e4d8","#eeeeec","#bcd9c4","#f47230","#c9b7e0"
a,r2,D,L,pa,tt=200.,148.,4.,11.8,np.radians(16),7.07; hb=ht=6.6
f=plt.figure(figsize=(15.5,10.4)); A=f.add_axes([.01,.17,.98,.76])
def P(q,fc,z=1,lw=1.1,**k): A.add_patch(Polygon(q,closed=True,fc=fc,ec=INK,lw=lw,zorder=z,**k))
def R(x0,x1,ri,ro,fc,z=3,**k):
    for s in (-1,1): P([(x0,a+s*ri),(x1,a+s*ri),(x1,a+s*ro),(x0,a+s*ro)],fc,z,**k)
def loc(c,t,r): return np.array([np.sin(c),np.cos(c)])*r+np.array([np.cos(c),-np.sin(c)])*t
def dim(p,q,txt,ext=(),off=(0,0)):
    for u,v in ext: A.plot([u[0],v[0]],[u[1],v[1]],color=MUT,lw=.6,zorder=8)
    A.annotate("",p,q,arrowprops=dict(arrowstyle="<|-|>",color=INK,lw=.8,shrinkA=0,shrinkB=0,mutation_scale=9),zorder=9)
    A.text((p[0]+q[0])/2+off[0],(p[1]+q[1])/2+off[1],txt,ha="center",va="center",fontsize=11,zorder=10,bbox=dict(fc="white",ec="none",pad=1))
def num(s,xy,xt): A.annotate(s,xy,xt,fontsize=12,ha="center",va="center",zorder=12,arrowprops=dict(arrowstyle="-",color=MUT,lw=.9),bbox=dict(boxstyle="circle,pad=.22",fc="white",ec=MUT,lw=.9))
# worm
half=46.; crest=r2-L/2; q=np.linspace(-np.arcsin(half/crest),np.arcsin(half/crest),120); low=np.c_[crest*np.sin(q),crest*np.cos(q)]
P(np.r_[low,np.c_[low[:,0],2*a-low[:,1]][::-1]],ST,2)
base=r2-hb; ho=lambda r: tt/2-(r-r2)*np.tan(pa); gw=D/np.cos(pa); prof=[]
for c in np.radians([-13.5,-4.5,4.5,13.5]):
    g=lambda r: ho(r)+gw; e=r2+ht+.7; P([loc(c,-g(crest-.5),crest-.5),loc(c,-g(e),e),loc(c,g(e),e),loc(c,g(crest-.5),crest-.5)],"white",3,.9)
    for s in (-1,1):
        u,n=np.array([-s*np.sin(pa),np.cos(pa)]),np.array([np.cos(pa),s*np.sin(pa)]); m=np.array([s*(tt/2+gw/2),0]); P([loc(c,*(np.array([0,r2])+m+u*i*L/2+n*j*D/2)) for i,j in ((-1,-1),(1,-1),(1,1),(-1,1))],RO,5,.8)
for c in np.radians(np.arange(-31.5,32,9)): prof+=[loc(c,-ho(base),base),loc(c,-ho(r2+ht),r2+ht),loc(c,ho(r2+ht),r2+ht),loc(c,ho(base),base)]
wb=np.linspace(np.radians(34),-np.radians(34),80); P(np.r_[prof,np.c_[112*np.sin(wb),112*np.cos(wb)]],WH,4)
# shaft and caps
P([(-112,a-22.5),(170,a-22.5),(170,a+22.5),(-112,a+22.5)],ST,2.5); A.add_patch(Rectangle((-half+.6,a-24),2*half-1.2,48,fc=ST,ec="none",zorder=2.6))
R(46,60,22.5,49,CAP,3); R(-60,-46,22.5,49,CAP,3)
# fixed end: ZARN
R(60,71.5,22.5,35,BR,6); R(108.5,120,22.5,35,BR,6); R(71.5,108.5,22.5,26,BR,6); R(77.5,102.5,30,40,BR,6)
R(71.7,77.3,27.5,34.3,RO,7); R(102.7,108.3,27.5,34.3,RO,7); R(80,100,26,30,RO,7); R(120,142,22.5,35,NU,6)
# carrier (housing end), clamped to the housing; wheel side cut back so that the teeth clear it
for s in (-1,1):
    o=[(64,49),(73,54),(82,59),(92,66)] if s<0 else [(64,49),(64,66),(92,66)]
    t=82 if s>0 else 67
    P([(64,a+s*35.8),(77.5,a+s*35.8),(77.5,a+s*40),(102.5,a+s*40),(102.5,a+s*t),(92,a+s*t)]+[(x,a+s*y) for x,y in o[::-1]],HO,2.2)
R(102.5,113,36.5,60,CAP,5)                                                      # clamp cover
for s in (-1,1): A.plot([98,118],[a+s*52]*2,color=INK,lw=2.2,zorder=6); A.plot([113,117],[a+s*52]*2,color=INK,lw=9,solid_capstyle="butt",zorder=6)
# floating end: NK45/20
R(-85,-65,24.5,27.5,BR,6); R(-83.5,-66.5,22.5,24.5,RO,7)
for s in (-1,1): P([(-63,a+s*27.5),(-90,a+s*27.5),(-90,a+s*(82 if s>0 else 63)),(-80,a+s*(82 if s>0 else 58)),(-80,a+s*(66 if s>0 else 58)),(-63,a+s*(66 if s>0 else 47))],HO,2.2)
A.axhline(a,color=MUT,lw=.7,ls=(0,(10,3,2,3)),zorder=11)
dim((60,292),(120,292),"60",[((60,249),(60,295)),((120,235),(120,295))]); dim((-85,292),(-65,292),"20",[((-85,228),(-85,295)),((-65,228),(-65,295))])
dim((-75,304),(90,304),"받침 사이 165",[((-75,228),(-75,307)),((90,282),(90,307))])
dim((153,a-40),(153,a+40),"Ø80",[((102,a-40),(156,a-40)),((102,a+40),(156,a+40))]); dim((-104,a-22.5),(-104,a+22.5),"Ø45")
for s,xy,xt in (("1",(-20,238),(-20,276)),("2",(0,125),(24,120)),("3",(53,240),(50,274)),("4",(90,236),(84,272)),("5",(131,230),(138,270)),("6",(-75,227),(-52,274)),("7",(97,268),(112,276)),("8",(108,250),(126,254)),("9",(-85,268),(-104,276))): num(s,xy,xt)
A.annotate("",(-97,a+34),(-75,a+34),arrowprops=dict(arrowstyle="<|-|>",color="#257de0",lw=1.6),zorder=12); A.text(-99,a+36.5,"열로 늘어나는\n쪽(미끄러짐)",fontsize=10,color="#1d61ad",ha="right",va="center",zorder=12)
A.annotate("",(122,134),(92,134),arrowprops=dict(arrowstyle="<|-|>",color="#257de0",lw=1.6)); A.text(126,134,"7을 옮겨 맞춘 뒤 클램프",fontsize=10,color="#1d61ad",ha="left",va="center")
A.set_xlim(-135,176); A.set_ylim(108,310); A.set_aspect("equal"); A.axis("off")
f.text(.03,.95,"웜 축 받침 추천안: 한쪽은 고정(4), 다른 쪽은 늘어나게(6)",fontsize=17)
f.text(.03,.115,"1 웜     2 휠     3 끝단 캡     4 ZARN4580-TV: 양방향 축 하중 + 반경 하중     5 로크너트 AM45\n6 니들 베어링 NK45/20: 반경 하중만     7 하우징 끝판     8 바깥 링 누름 덮개     9 하우징",fontsize=12,linespacing=1.8)
f.text(.03,.04,"단위 mm. 휠 320 mm 시제품 기준. 베어링과 너트 치수는 카탈로그 값, 하우징과 덮개 모양은 가정이다.\n7의 아래쪽은 휠의 이에 닿지 않게 깎았다. 축은 6이 닿는 자리를 직접 경화하고 연삭한다.",fontsize=10.5,color=MUT,linespacing=1.7)
f.savefig("../추천_받침_단면.png",dpi=130)
import math
for x,y in ((64,49),(73,54),(82,59),(92,66)): print("carrier corner clearance to tooth tips",x,round(math.hypot(x,200-y)-(r2+ht),1),"(tips at",r2+ht,") to the 160 mm outside radius",round(math.hypot(x,200-y)-160,1))
print("left", [round(math.hypot(x,200-y)-160,1) for x,y in((63,47),(80,58),(90,63))], "right flange",round(math.hypot(92,133)-160,1), round(math.hypot(102.5,133)-160,1))
