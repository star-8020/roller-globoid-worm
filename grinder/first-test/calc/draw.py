"""Shop drawings (A3) from parts.py. python draw.py -> ../도면.pdf"""
import numpy as np, pickle, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle, Polygon, Rectangle, Arc
from parts import *
plt.rcParams["font.family"]="NanumGothic"; plt.rcParams["axes.unicode_minus"]=False
K="#111"; F="#e3e8ee"; H="#c9d3de"
class S:
    """one view: model mm on an A3 sheet at a true scale; x0,y0 = place of the model origin on the sheet in mm"""
    def __init__(s,ax,x0,y0,sc): s.a,s.x,s.y,s.k=ax,x0,y0,sc
    def p(s,x,y): return s.x+np.asarray(x)*s.k,s.y+np.asarray(y)*s.k
    def line(s,xs,ys,lw=1.1,c=K,ls="-",z=4): s.a.plot(*s.p(xs,ys),lw=lw,color=c,ls=ls,zorder=z)
    def cl(s,x0,y0,x1,y1): s.line([x0,x1],[y0,y1],.6,"#666",(0,(10,3,2,3)),3)
    def poly(s,pts,fc=F,lw=1.2,z=3,ls="-"): q=np.array(pts,float); x,y=s.p(q[:,0],q[:,1]); s.a.add_patch(Polygon(np.c_[x,y],closed=True,fc=fc,ec=K,lw=lw,zorder=z,ls=ls))
    def rect(s,x0,y0,x1,y1,**k): s.poly([(x0,y0),(x1,y0),(x1,y1),(x0,y1)],**k)
    def circ(s,x,y,d,fc="none",lw=1.1,ls="-",z=4): s.a.add_patch(Circle(s.p(x,y),d/2*s.k,fc=fc,ec=K if ls=="-" else "#666",lw=lw,ls=ls,zorder=z))
    def dim(s,x0,y0,x1,y1,t,off=8,side=None,fs=8.6):
        """dimension between two points, drawn off mm (sheet) away to the left of the direction"""
        a,b=np.array(s.p(x0,y0),float),np.array(s.p(x1,y1),float); d=b-a; L=np.hypot(*d); d/=L; n=np.array([-d[1],d[0]])
        if side=="h": d=np.array([1.,0]) if b[0]>a[0] else np.array([-1.,0]); n=np.array([0,1.])
        if side=="v": d=np.array([0,1.]) if b[1]>a[1] else np.array([0,-1.]); n=np.array([1.,0])
        if side in("h","v"):
            i=1 if side=="h" else 0; lev=(max(a[i],b[i]) if off>0 else min(a[i],b[i]))+off; A_,B_=a.copy(),b.copy(); A_[i]=B_[i]=lev
        else: A_,B_=a+n*off,b+n*off
        for u,v in((a,A_),(b,B_)): s.a.plot([u[0],v[0]],[u[1],v[1]],lw=.5,color="#333",zorder=5)
        s.a.annotate("",xy=B_,xytext=A_,arrowprops=dict(arrowstyle="<|-|>",lw=.6,color="#111",mutation_scale=7,shrinkA=0,shrinkB=0),zorder=6); m=(A_+B_)/2; ang=np.degrees(np.arctan2(*(B_-A_)[::-1])); ang=(ang+90)%180-90
        s.a.text(*m,t,fontsize=fs,rotation=ang,rotation_mode="anchor",ha="center",va="center",bbox=dict(fc="white",ec="none",pad=.6),zorder=7)
    def note(s,x,y,t,dx,dy,fs=8.6,ha=None):
        q=s.p(x,y); s.a.annotate(t,xy=q,xytext=(q[0]+dx,q[1]+dy),fontsize=fs,ha=ha or ("left" if dx>=0 else "right"),va="center",arrowprops=dict(arrowstyle="-|>",lw=.6,color="#111",mutation_scale=6),zorder=8,bbox=dict(fc="white",ec="none",pad=.5))
def sheet(pdf,title,n,sub=""):
    f=plt.figure(figsize=(420/25.4,297/25.4)); a=f.add_axes([0,0,1,1]); a.set_xlim(0,420); a.set_ylim(0,297); a.axis("off"); a.add_patch(Rectangle((7,7),406,283,fc="none",ec=K,lw=1)); a.text(14,281,title,fontsize=16,weight="bold",va="center"); a.text(14,273,sub,fontsize=9,color="#444",va="center")
    a.text(408,12,f"20:1 구동부 첫 실험 / 도면 {n} / 2026-12-27 / 단위 mm / 지시 없는 공차 ±0.1, 모서리 0.5 모따기",fontsize=8,ha="right",color="#444"); return f,a
def pol(r,d): return r*np.cos(np.radians(d)),r*np.sin(np.radians(d))
def arc(r,a0,a1,n=60): t=np.radians(np.linspace(a0,a1,n)); return list(zip(r*np.cos(t),r*np.sin(t)))
def txt(a,x,y,lines,fs=9): a.text(x,y,"\n".join(lines),fontsize=fs,va="top",linespacing=1.6)
def threeD(a,cx,cy,w,el=30,az=-50,skip=(),px=1500):
    """depth-buffer picture of the solids, put on the sheet at (cx,cy), w mm wide"""
    tri=pickle.load(open("/tmp/w/tri.pkl","rb")); e,z=np.radians(el),np.radians(az); vd=np.array([np.cos(e)*np.cos(z),np.cos(e)*np.sin(z),np.sin(e)]); rt=np.array([-np.sin(z),np.cos(z),0]); up=np.cross(vd,rt); L=vd*.55+rt*.25+up*.8; L/=np.linalg.norm(L)
    col={"0":(.80,.84,.89),"1":(.95,.76,.54),"B":(.86,.86,.88),"G":(.88,.62,.40)}; spec={"01_base":(.92,.92,.92),"03_arm":(.76,.89,.79),"04_shoe":(.58,.80,.64),"08_upper_plate":(.72,.82,.95),"07_lower_plate":(.80,.87,.96)}; TT,CC=[],[]
    for k,ss in tri.items():
        if k in skip: continue
        for v,t in ss: TT.append(v[t]); CC.append(np.tile(spec.get(k,col[k[0]]),(len(t),1)))
    y=np.linspace(A,0,30); ph=np.linspace(0,np.pi/2,30); xb=R+.4; c=np.stack([0*y+xb,y,0*y+ZBAND],1); d=np.stack([np.cos(ph),0*ph,np.sin(ph)],1)*WB/2; lo,hi=list(c-d),list(c+d)
    for u in np.radians(np.linspace(0,-26,20))[1:]: q=np.array([xb*np.cos(u),xb*np.sin(u),ZBAND]); lo.append(q-[0,0,WB/2]); hi.append(q+[0,0,WB/2])
    lo,hi=np.array(lo),np.array(hi); b=np.concatenate([np.stack([lo[:-1],hi[:-1],hi[1:]],1),np.stack([lo[:-1],hi[1:],lo[1:]],1)]); TT.append(b); CC.append(np.tile((.10,.42,.86),(len(b),1)))
    T=np.concatenate(TT); C=np.concatenate(CC); n=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]); n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-12; C=np.clip(C*(.52+.5*np.abs(n@L))[:,None],0,1)
    X=np.stack([T@rt,T@up,T@vd],-1); m0,m1=X[...,:2].reshape(-1,2).min(0),X[...,:2].reshape(-1,2).max(0); k=px/(m1[0]-m0[0]); h=int((m1[1]-m0[1])*k)+2; Z=np.full((h,px+2),-1e9); I=np.ones((h,px+2,3)); P=(X[...,:2]-m0)*k
    for p,zz,c in zip(P,X[...,2],C):
        x0,y0=np.floor(p.min(0)).astype(int); x1,y1=np.ceil(p.max(0)).astype(int)+1; (ax,ay),(bx,by),(cx_,cy_)=p; D_=(by-cy_)*(ax-cx_)+(cx_-bx)*(ay-cy_)
        if abs(D_)<1e-9: continue
        gx,gy=np.meshgrid(np.arange(x0,min(x1,px+2)),np.arange(y0,min(y1,h))); u=((by-cy_)*(gx-cx_)+(cx_-bx)*(gy-cy_))/D_; v=((cy_-ay)*(gx-cx_)+(ax-cx_)*(gy-cy_))/D_; ins=(u>=-1e-3)&(v>=-1e-3)&(u+v<=1.001)
        if not ins.any(): continue
        zq=u*zz[0]+v*zz[1]+(1-u-v)*zz[2]; ok=ins&(zq>Z[gy,gx]); Z[gy[ok],gx[ok]]=zq[ok]; I[gy[ok],gx[ok]]=c
    ed=np.zeros(Z.shape,bool); g=np.abs(np.diff(Z,axis=0)); ed[1:]|=g>6; g=np.abs(np.diff(Z,axis=1)); ed[:,1:]|=g>6; I[ed]*=.35; ht=w*h/px; a.imshow(I,origin="lower",extent=(cx-w/2,cx+w/2,cy-ht/2,cy+ht/2),zorder=1,interpolation="antialiased"); a.set_xlim(0,420); a.set_ylim(0,297); a.set_aspect("auto")
def bal(a,n,xy,at): a.annotate("",xy=xy,xytext=at,arrowprops=dict(arrowstyle="-",lw=.7,color="#444"),zorder=20); a.add_patch(Circle(at,4.2,fc="white",ec=K,lw=.9,zorder=21)); a.text(*at,str(n),fontsize=9,ha="center",va="center",zorder=22)
def main():
    pdf=PdfPages("../도면.pdf")
    # ---------------- 1 assembly
    f,a=sheet(pdf,"1. 조립도",1,"척도 약 1:3. 가운데 위치(선회 각도 0°). 덮개와 연삭 부분은 아직 없다.")
    v=S(a,86,122,1/3.3); v.rect(W0,D0,W1,D1,fc="#f2f2f2",z=1); v.poly(arc(61,28.7,326,60)+arc(228,A0+3,A1-3)[0:0]+[pol(61,-28)],z=2) if 0 else None
    v.poly(arc(228,A0+3,A1-3)+[pol(40,A1-3),pol(40,A0+3)],fc="#d3e8d8",z=2); v.poly(arc(R,A0,A1)+arc(190,A1,A0),fc="#b8dcc1",z=3)
    v.circ(0,0,290,fc="#dbe5f1",z=5); 
    for k in range(40): v.circ(*pol(RP,9*k+4.5),20,lw=.4,ls=(0,(2,2)),z=6)
    v.circ(0,0,16,z=7); [v.circ(*pol(100,45*k),6.8,lw=.7,z=7) for k in range(8)]
    for x0,x1 in((XL-TC,XL),(XR,XR+TC)): v.rect(x0,A-65,x1,A+65,fc=H,z=6)
    v.rect(XG-12.5,A-90,XG+12.5,A+90,fc="#eed3b8",z=5); v.rect(XG-12.5,A-32.5,XG+12.5,A+32.5,fc="#e5b78c",z=9); v.rect(XG+12.5,A-20,XG+24.5,A+20,fc="#e5b78c",z=9)
    v.rect(XS0+54.5,A-15,XS0+LS,A+15,fc="#f3dfc6",z=8); v.rect(XD-9,A-RD,XD+9,A+RD,fc="#eed3b8",z=7); v.rect(50,A-75,70,A+75,fc="#f3dfc6",z=9); v.rect(XS0,A-11,XG-12.5,A+11,fc="#f3dfc6",z=8)
    v.line([R,R],[0,A],2.2,"#1d6fd6",z=6); q=np.array(arc(R,0,-26)); v.line(q[:,0],q[:,1],2.2,"#1d6fd6",z=6); v.line([145,145],[0,-235],1.2,"#b0402a",z=6); v.circ(145,-232,14,fc="#e8c0b4",z=7)
    v.rect(-10,132,10,152,fc="#fff",z=9); v.cl(-215,A,320,A); v.cl(0,-210,0,262); v.cl(-160,0,262,0)
    for n,x,y,dx,dy in((1,-200,-190,-6,-8),(4,205,40,34,4),(3,150,-20,60,-15),(8,-60,-60,-40,-24),(9,XR+20,A+50,12,14),(12,120,A,0,30),(13,60,A+60,0,22),("G1",XG,A+10,-22,30),("G2",XG,A-80,-22,-12),(11,XD,A-30,28,-10),("B3",R,100,30,2),(14,145,-200,20,-6),(15,0,142,-30,-8)): bal(a,n,v.p(x,y),tuple(np.array(v.p(x,y))+(dx,dy)))
    v.dim(0,0,0,A,"200 ±0.02",-52); v.dim(0,D0,R,D0,"240",-6,"h")
    w=S(a,268,240,1/3.5)       # side view from +x, y to the right
    w.rect(D0,Z_BASE-30,D1,Z_BASE,fc="#f2f2f2",z=1); w.rect(-102.5,Z_BASE,102.5,Z_BB,fc=H); w.rect(-82.5,Z_BB,82.5,Z_AB,fc="#f1d9a0"); w.rect(-107,Z_AB,107,Z_AT,fc="#d3e8d8"); w.rect(-124,Z_AT,105,Z_ST,fc="#b8dcc1"); w.rect(-62.5,Z_AT,62.5,Z_LB,fc=F,z=2); w.rect(-145,Z_LB,145,Z_LT,fc="#dbe5f1"); w.rect(-145,Z_UB,145,Z_UT,fc="#dbe5f1")
    for y in(-RP,RP): w.circ(y,Z_LT-GD+10,20,fc="white"); w.circ(y,Z_LT-GD+10+HB,20,fc="white")
    w.rect(A-65,Z_BASE,A+65,35,fc=H,z=2); w.circ(A,0,60,ls="--",z=6); w.circ(A,-AG,175,ls="--",z=6); w.circ(A,-AG,2*RD,fc="#eed3b8",z=5); w.circ(A,0,30,fc="#f3dfc6",z=6); w.circ(A,-AG,40,fc="#f3dfc6",z=6); w.line([0,A],[ZBAND]*2,2.2,"#1d6fd6",z=7); w.cl(0,-260,0,40)
    for n,x,y,dx,dy in((2,-95,-205,-16,2),("B1",-78,-184,-24,4),(6,-55,-130,-32,2),(7,-140,-104,-10,8),("B2",-RP,-85,-24,12),(8,-100,-55,0,14)): bal(a,n,w.p(x,y),tuple(np.array(w.p(x,y))+(dx,dy)))
    w.dim(0,Z_UT,0,Z_BASE,"165",-60,"v") if 0 else None; w.dim(A+65,0,A+65,Z_BASE,"215",10,"v"); w.dim(A+65,0,A+65,-AG,"117.5 ±0.03",4,"v"); w.dim(-145,Z_UT,-145,0,"50",-14,"v")
    a.text(268,262,"옆모습 (오른쪽에서 봄)",fontsize=10,ha="center"); a.text(96,268-60,"",fontsize=1)
    threeD(a,276,92,172,skip=("09_plate_right","10_centre_fast_R","10_centre_drum_R")); a.text(276,17,"입체 모습. 오른쪽 센터 판은 띠(파랑)가 보이도록 뺐다.",fontsize=8.5,color="#555",ha="center")
    txt(a,366,262,["1 받침판","2 베어링 받침 링","3 부채 팔","4 부채 테 (R240)","5 밀기 블록 2개","6 허브","7 아래 분할판","8 위 분할판","9 센터 판 2개","10 센터 핀 4개","11 드럼 축","12 시험 축 (나중에 웜 자리)","13 반 바퀴 막대","14 추 10 kg, 줄, 도르래","15 다이얼이 닿는 블록","","B1 크로스 롤러 링 RU124","B2 볼 20 mm, 80개","B3 강철 띠 12.7 × 0.1","G1 기어 24 (m 2.5)","G2 기어 70 (m 2.5)"],9.2)
    pdf.savefig(f); f.savefig("/tmp/w/s1.png",dpi=70); f.savefig("../조립도.png",dpi=110); plt.close(f)
    # ---------------- 2 base, centre plates, pedestal
    f,a=sheet(pdf,"2. 받침판(1), 베어링 받침 링(2), 센터 판(9), 센터 핀(10)",2); v=S(a,88,160,1/3.9); v.rect(W0,D0,W1,D1); v.circ(0,0,60); [v.circ(*pol(93,45+90*k),6.8) for k in range(4)]
    for x in(XL-TC/2,XR+TC/2):
        for y in(A-45,A+45): v.poly([(x-5.5,y-12),(x+5.5,y-12),(x+5.5,y+12),(x-5.5,y+12)],fc="white"); v.cl(x-14,y,x+14,y)
        v.cl(x,A-70,x,A+62)
    v.cl(W0,0,W1,0); v.cl(0,D0,0,D1); v.cl(W0,A,W1,A)
    v.dim(W0,D0,W1,D0,"550",-16,"h"); v.dim(W0,D0,0,D0,"225",-8,"h"); v.dim(W0,D0,W0,D1,"480",-16,"v"); v.dim(W0,D0,W0,0,"215",-8,"v"); v.dim(0,0,XR+TC/2,0,"288",-20,"h"); v.dim(0,0,XL-TC/2,0,"190",-20,"h"); v.dim(XR+TC/2,A-45,XR+TC/2,A+45,"90",16,"v"); v.dim(0,0,0,A,"200",10); v.note(*pol(93,45),"4-M8 관통, PCD 186",20,12); v.note(XL-TC/2,A-45,"긴 구멍 11 × 35, 4곳\n뒤에서 폭 20, 깊이 12",8,-14)
    txt(a,16,78,["1 받침판: SS400, 두께 30, 약 61 kg. 윗면 평면 연삭 0.02 (외주). 1개","아래에 높이 조절 발 3개. 긴 구멍은 센터 판을 앞뒤로 ±12 옮겨 축 사이 거리를 맞추는 자리다."])
    u=S(a,242,207,.44); u.rect(-65,Z_BASE+85-0,65,35+85,z=2); 
    for z in(0,-AG): u.circ(0,z+85,20,fc="white"); u.cl(-22,z+85,22,z+85)
    u.cl(0,-140,0,128); u.dim(-65,Z_BASE+85,65,Z_BASE+85,"130",-12,"h"); u.dim(-65,Z_BASE+85,-65,120,"250",-26,"v"); u.dim(-65,Z_BASE+85,-65,85,"215 ±0.05",-17,"v"); u.dim(-65,85-AG,-65,85,"117.5 ±0.03",-8,"v"); u.note(0,85,"2-Ø20 H7 관통",24,16)
    s_=S(a,322,207,.44); s_.rect(-20,-130,20,120); [s_.line([-20,20],[85+z+q]*2,.8,ls="--") for z in(0,-AG) for q in(-10,10)]; s_.dim(-20,-130,20,-130,"40",-12,"h"); [s_.line([-5,-5,5,5],[-130,-105,-105,-130],.8,ls="--")]; s_.note(5,-108,"밑면 2-M10, 깊이 25\n간격 90",12,-2); s_.note(0,85+0,"M8 고정 나사\n(구멍마다 옆에서)",16,18)
    a.text(212,131,"9 센터 판: S45C, 2개. 두 장을 포개어 Ø20 두 구멍을 한 번에 뚫고 리밍한다.\n두 구멍의 거리보다 두 판이 서로 같은 것이 중요하다.",fontsize=9,va="top")
    u=S(a,264,84,.52); hw=102.5
    u.poly([(-hw,0),(-67,0),(-67,HP),(-82.5,HP),(-82.5,HP+3),(-hw,HP+3)]); u.poly([(hw,0),(67,0),(67,HP),(82.5,HP),(82.5,HP+3),(hw,HP+3)]); u.cl(0,-6,0,32); u.dim(-hw,0,hw,0,"Ø205",-13,"h"); u.dim(-67,0,67,0,"Ø134",-6,"h"); u.dim(-82.5,HP+3,82.5,HP+3,"Ø165 +0.05/+0.02",7,"h"); u.dim(hw,0,hw,HP,"%.1f"%HP,7,"v"); u.dim(hw,HP,hw,HP+3,"3",13,"v")
    a.text(212,62,"2 베어링 받침 링: S45C 1개. 위 자리와 밑면 평행 0.01.\n자리에 10-M5 깊이 12, PCD 148 / 바깥에 4-Ø9 관통, PCD 186 (45°부터)\n바깥 링만 받친다. 안쪽 링에 닿으면 안 된다.",fontsize=9,va="top")
    u=S(a,346,88,.85); u.poly([(0,0),(17.32,10),(57,10),(57,-10),(17.32,-10)]); u.cl(-5,0,62,0); u.dim(17.32,-10,57,-10,"40",-8,"h"); u.dim(57,-10,57,10,"Ø20 h6",9,"v") ; u.note(9,5,"60°",-6,12)
    a.text(344,62,"10 센터 핀: SUJ2 4개, HRC 58 이상.\n원뿔 끝은 물린 채로 갈거나 래핑한다.\n(외주 원통 연삭 권장)",fontsize=9,va="top")
    pdf.savefig(f); f.savefig("/tmp/w/s2.png",dpi=70); plt.close(f)
    # ---------------- 3 arm, shoe
    f,a=sheet(pdf,"3. 부채 팔(3), 부채 테(4), 밀기 블록(5), 띠 누름쇠",3); v=S(a,50,175,.58); v.poly(arc(228,A0+3,A1-3)+arc(61,A1-3+8,360+A0+3-8)[0:],z=2); v.circ(0,0,80.2,fc="white"); v.circ(0,0,97,ls="--",lw=.6); [v.circ(*pol(48.5,36*k),5.5,lw=.8) for k in range(10)]
    [v.circ(*pol(212,q),6.8) for q in(-22,-2.5,17)]; [v.circ(*pol(172,q),5) for q in(-16,11)]; v.cl(-70,0,245,0); [v.cl(0,0,*pol(240,q)) for q in(A0+3,A1-3)]
    v.dim(-61,0,61,0,"Ø122",-48,"h"); v.dim(0,0,*pol(228,A1-3),"R228",0); v.note(0,-40.1,"Ø80.2",-8,-26); v.note(*pol(48.5,108),"10-Ø5.5, PCD 97",10,30); v.note(*pol(212,17),"3-M8 관통, R212\n17°, -2.5°, -22°",18,26); v.note(*pol(172,-16),"2-M6 관통, R172\n11°, -16°",-34,-40); v.note(*pol(200,A0+3),"-28°",8,-14); v.note(*pol(215,A1-3),"+23°",8,8)
    txt(a,16,88,["3 부채 팔: SS400, 두께 14, 레이저 절단 뒤 양면 평면 가공(평행 0.02). 1개","큰 구멍 Ø80.2는 허브에 끼우는 자리."])
    v=S(a,176,175,.58); v.poly(arc(R,A0,A1)+arc(190,A1,A0),z=2); [v.circ(*pol(212,q),10) for q in(-22,-2.5,17)]; v.cl(170,0,255,0); [v.cl(*pol(150,q),*pol(250,q)) for q in(A0,A1)]
    v.dim(0,0,*pol(R,8),"R240 ±0.05 (바깥 테)",0); v.dim(0,0,*pol(190,-11),"R190",0); v.note(*pol(212,17),"3-Ø10, R212\n17°, -2.5°, -22°",-60,22); [v.line(*zip(pol(R,q),pol(R-12,q)),1.4) for q in(-29.6,-27.2)]; v.note(*pol(R,-29.6),"테에 2-M4 깊이 12\n-29.6°, -27.2°, 두께 가운데",10,-14); v.note(*pol(R,A1),"+26°",8,6); v.note(*pol(191,A0),"-31°",-14,-4); v.circ(0,0,4); a.text(176,157,"부채 테의 중심\n(선회축)",fontsize=8.5,ha="left",va="top",bbox=dict(fc="white",ec="none",pad=.6),zorder=9)
    txt(a,176,88,["4 부채 테: S45C, 두께 14 ±0.05. 1개. CNC 밀링 외주 권장, 한 번에 물려 R240과 구멍까지.","테 면은 밑면에 직각 0.02, Ra 0.8. 반경이 0.05 틀려도 나중에 밀어서 맞추지만,","테를 따라 서서히 변하는 양은 0.02 안이어야 한다.","비율이나 감는 각이 바뀌면 이 부품과 드럼만 다시 만든다."])
    v=S(a,364,236,1); v.rect(-10,-10,10,10); v.circ(0,0,6.6); v.line([-10,10],[7,7],.7,ls="--"); v.dim(-10,-10,10,-10,"20",-7,"h"); v.dim(10,-10,10,10,"20",7,"v"); a.text(340,216,"5 밀기 블록: S45C 두께 14, 2개.\n가운데 Ø6.6, 옆면에 M5 관통 탭\n(테를 바깥으로 미는 나사)",fontsize=9,va="top")
    v=S(a,364,180,1.3); v.rect(-10,-6,10,6); [v.circ(x,0,4.4) for x in(-5,5)]; v.dim(-10,-6,10,-6,"20",-7,"h"); v.dim(-5,0,5,0,"10",16,"h"); v.dim(10,-6,10,6,"12",7,"v"); a.text(340,160,"띠 누름쇠: S45C 두께 3, 2개 (테와 드럼에 하나씩).\n안쪽 모서리를 R0.5로 둥글린다.\n띠에는 Ø4.4 구멍 2개를 10 간격으로 뚫는다.\n띠 길이 450 (구멍 쪽 여유 포함)",fontsize=9,va="top")
    pdf.savefig(f); f.savefig("/tmp/w/s3.png",dpi=70); plt.close(f)
    # ---------------- 4 shafts
    f,a=sheet(pdf,"4. 드럼 축(11), 시험 축(12), 반 바퀴 막대(13)",4); v=S(a,40,225,.8); X=lambda x:x-XS0
    v.rect(0,-20,LS,20); v.rect(X(XD-9),-RD,X(XD+9),RD,z=5); v.cl(-8,0,LS+8,0); 
    for x,q in((0,5),(LS,-5)): v.line([x,x+q,x],[2.9,0,-2.9],.8,z=6)
    v.dim(0,-20,LS,-20,"418",-26,"h"); v.dim(X(XD),-RD,LS,-RD,"18",-8,"h") if 0 else None; v.dim(0,-20,X(XD-9),-20,"391",-18,"h"); v.dim(X(XD-9),RD,X(XD+9),RD,"18",7,"h"); v.dim(LS,-20,LS,20,"Ø40",12,"v"); v.note(X(XD),RD,"Ø69.91 ±0.01 (드럼)\n흔들림 0.002, Ra 0.4",-34,18); v.dim(X(XG-12.5),20,X(XG+24.5),20,"기어 자리 37",9,"h"); v.dim(0,20,X(XG-12.5),20,"17.5",9,"h"); v.note(X(XG+6),-20,"기어 구멍(Ø40 H7)을 재고\n틈 0.003~0.005로 맞춰 깎는다. 흔들림 0.002",8,-22); v.note(X(XD)+4,-RD,"폭 가운데 2-M4 깊이 10,\n둘레로 10 간격",6,-20)
    txt(a,16,176,["11 드럼 축: S45C 1개 (Ø75 환봉). 양 끝 60° 센터 구멍(A형 3.15)을 먼저 래핑하고, 드럼과 기어 자리는 센터 사이에서 한 번에 마지막 가공한다.","드럼 지름은 띠 두께의 절반까지 넣은 값이다: (240 + 0.05) × 70/24 ÷ 20 - 0.05 = 반경 34.957.  원통 연삭 외주 권장."])
    v=S(a,40,128,.8); v.rect(0,-11,54.5,11); v.rect(54.5,-15,LS,15); v.cl(-8,0,LS+8,0); [v.line([x,x+q,x],[2.9,0,-2.9],.8,z=6) for x,q in((0,5),(LS,-5))]
    v.dim(0,-15,LS,-15,"418",-14,"h"); v.dim(0,-11,54.5,-11,"54.5",-9,"h"); v.dim(LS,-15,LS,15,"Ø30 h6",12,"v"); v.note(36,11,"기어 구멍(Ø22 H7)을 재고\n틈 0.003~0.005로 맞춰 깎는다. 흔들림 0.002",12,16)
    txt(a,16,98,["12 시험 축: S45C 1개. 센터 구멍 래핑. 실험이 끝나면 이 자리에 웜이 들어간다.","기어는 두 축 모두 록타이트 641로 붙인다. 도는 힘이 작아 키는 쓰지 않는다."])
    v=S(a,82,52,.8); v.rect(-75,-20,75,20); v.circ(0,0,30,fc="white"); [v.circ(y,0,10,fc="white") for y in(-60,60)]; v.line([0,0],[15,20],1.6); v.cl(-80,0,80,0); v.dim(-60,0,60,0,"120 ±0.02",24,"h"); v.dim(-75,-20,75,-20,"150",-8,"h"); v.dim(75,-20,75,20,"40",8,"v"); v.note(0,15,"Ø30 H7, 한쪽을 톱질해\nM6로 조인다",52,20); v.note(-60,0,"2-Ø10 맞춤핀, 20 나오게",12,-27,ha="center")
    txt(a,170,60,["13 반 바퀴 막대: S45C 150 × 40 × 20. 1개.","핀 하나를 받침판에 세운 다이얼에 대고, 축을 반 바퀴 돌려 다른 핀을 같은 눈금에 댄다.","두 핀이 정확히 180°가 아니어도 괜찮다. 반 바퀴씩 번갈아 재면 그 오차가 드러나 계산에서 빠진다.","핀 사이가 넉넉해 다이얼을 0.003까지 맞추면 결과에는 0.0004만 남는다."])
    pdf.savefig(f); f.savefig("/tmp/w/s4.png",dpi=70); plt.close(f)
    # ---------------- 5 hub and ball plates
    f,a=sheet(pdf,"5. 허브(6), 아래 분할판(7), 위 분할판(8)",5); v=S(a,66,212,.68)
    for s in(-1,1): v.poly([(s*7,-30),(s*39.98,-30),(s*39.98,0),(s*62.5,0),(s*62.5,HH),(s*30,HH),(s*30,HH+5),(s*7,HH+5)])
    v.cl(0,-36,0,56); v.dim(-62.5,0,62.5,0,"Ø125",-34,"h"); v.dim(-39.98,-30,39.98,-30,"Ø80 g6",-7,"h") ; v.dim(-30,HH+5,30,HH+5,"Ø60 h6",8,"h"); v.dim(62.5,0,62.5,HH,"%.1f ±0.1"%HH,9,"v"); v.dim(62.5,0,62.5,-30,"30",9,"v"); v.dim(62.5,HH,62.5,HH+5,"5",15,"v"); v.note(0,10,"M16 관통",26,-3)
    txt(a,16,152,["6 허브: S45C 1개. 두 끝면 평행 0.005, Ø80과 Ø60 동심 0.01.","밑면: 10-M5 깊이 16, PCD 97. 윗면: 6-M8 깊이 20, PCD 95 (18°부터).","아래에서 M5 × 45 열 개로 베어링 안쪽 링, 팔, 허브를 한꺼번에 조인다."])
    for yy,top,n in((240,True,"7 아래 분할판"),(178,False,"8 위 분할판")):
        v=S(a,285,yy,.75); 
        for s in(-1,1):
            g=[(s*117.455,22),(s*117.455,14),(s*138,14),(s*138,22)] if top else [(s*138,0),(s*138,8),(s*117.455,8),(s*117.455,0)]
            i=30 if top else 8.5; v.poly([(s*8.5,0 if not top else 5),(s*8.5,22)]+(g if top else [])+[(s*145,22),(s*145,0)]+([] if top else g)+([(s*30,0),(s*30,5)] if top else []))
            v.circ(s*RP,24 if top else -2,20,lw=.7,ls=(0,(3,2)))
        v.cl(0,-8,0,32); v.dim(-145,0,145,0,"Ø290",-16 if top else -22,"h"); v.dim(145,0,145,22,"22",9,"v"); v.dim(-117.455,22 if top else 0,117.455,22 if top else 0,"Ø234.91  +0.005 / -0.010",13 if top else -12,"h"); v.dim(-145,14 if top else 0,-145,22 if top else 8,"8",-7,"v"); a.text(285,yy+8,n,fontsize=10,weight="bold",ha="center",va="center",bbox=dict(fc="white",ec="none",pad=1),zorder=9)
    txt(a,196,152,["7, 8 분할판: S45C 각 1개. 홈 바깥지름 276. 홈 바닥은 평면 0.005, 한 번에 물려 바닥과 Ø234.91을 깎는다.","7: 가운데 밑면 Ø60 H7 깊이 5, Ø17 관통, 6-Ø9 PCD 95 (18°부터, Ø15 깊이 9). 바깥 둘레에 줄 홈 폭 3 깊이 1.","8: Ø17 관통, 윗면 8-M8 관통 PCD 200. 밑면 홈은 7과 같은 치수, 윗면 평면 0.01."])
    v=S(a,80,92,.9)
    for k in range(4): v.circ(20*k,0,20,fc="#eef"); 
    for k in range(3): v.circ(20*k+10,HB,20,fc="#ffe9d6")
    v.line([-14,74],[-10,-10],1.4); v.line([-14,74],[HB+10]*2,1.4); v.dim(0,0,10,HB,"20",0) ; v.dim(74,0,74,HB,"17.32",8,"v") ; v.dim(-14,-10,-14,HB+10,"37.32",-8,"v")
    txt(a,16,70,["볼이 앉는 모양: 위 볼 하나가 아래 볼 두 개 사이에 앉는다. 40곳이 함께 눌려 오차를 고르게 나눈다.","1) 아래 볼 40개를 홈에 넣고 허브 둘레 Ø234.91을 맞춘다. 볼 사이 틈을 다 합쳐 0.02 이하(필러 게이지).","2) 틈이 0.02를 넘으면 Ø234.91을 0.005씩 더 깎는다. 볼이 허브에서 0.01쯤 뜨는 것은 괜찮다.","3) 아래 볼을 에폭시로 붙인다. 위 볼을 얹고 위 판을 덮어 M16을 25 N·m로 조인 채 위 볼을 붙인다.","    위 볼과 아래 볼 사이에는 이형제를 바른다. 굳은 뒤 한 칸씩 돌려 40칸 모두 앉는지 본다."])
    v=S(a,300,74,.36); v.circ(0,0,290,fc=F); v.circ(0,0,276); v.circ(0,0,2*117.455); [v.circ(*pol(RP,9*k),20,lw=.5) for k in range(40)]; [v.circ(*pol(47.5,18+60*k),15,lw=.7) for k in range(6)]; v.circ(0,0,17); a.text(236,74,"7 아래 분할판\n위에서 본 모습",fontsize=9,ha="right")
    pdf.savefig(f); f.savefig("/tmp/w/s5.png",dpi=70); plt.close(f); pdf.close()
if __name__=="__main__": main(); print("ok")
