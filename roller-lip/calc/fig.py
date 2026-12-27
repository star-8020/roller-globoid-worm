"""단면 그림. python3 fig.py -> 그림1_턱_단면.png"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
plt.rcParams.update({'font.family':'NanumGothic','axes.unicode_minus':False})
T=np.tan(np.radians(16)); CO,SI=np.cos(np.radians(16)),np.sin(np.radians(16)); D,L,Y0,H,C,E,BOT=4.,13.8,1.,2.,.05,.02,.2; YR=Y0+L/2-.2-H
INK,MUT,ST,WH,ORG,BLU,RED='#222','#666','#d5dbe1','#bcd6f5','#f47230','#257de0','#c62828'
w=lambda h: 7.07/2-h*T                          # half thickness of the tooth at height h above the pitch line (h + = towards the worm core)
def P(a,q,fc,z,**k): k={'ec':INK,'lw':1.1,**k}; a.add_patch(Polygon(np.array(q),closed=True,fc=fc,zorder=z,**k))
def ax_(s): return np.array([-s*SI,CO]),np.array([s*CO,SI])        # along the roller (to the core), tooth -> raceway
def roller(a,s,L,y0,fc,z=5,tilt=0.,shift=0.,piv=0.,**k):
    """tilt > 0: 바깥 끝(아래)이 홈 가운데로. piv: 도는 자리(롤러 길이 좌표), 톱니 쪽 옆면"""
    u,n=ax_(s); c0=np.array([s*(7.07/2+D/2/CO),0.]); o=[]
    for y,d in ((-L/2,-1.8),(-L/2+.2,-2),(L/2-.2,-2),(L/2,-1.8),(L/2,1.8),(L/2-.2,2),(-L/2+.2,2),(-L/2,1.8)):
        yy,dd=y+y0-piv,d+2; yy,dd=yy*np.cos(tilt)-dd*np.sin(tilt),yy*np.sin(tilt)+dd*np.cos(tilt); o.append(c0+u*(yy+piv)+n*(dd-2-shift))
    P(a,o,fc,z,**k)
def worm(a,lip,L,y0):
    top=11.8; crest=-5.67; edge=17; q=[(-edge,top),(-edge,crest)]
    for s in (-1,1):
        u,n=ax_(s); c0=np.array([s*(7.07/2+D/2/CO),0.]); p=lambda y,d: tuple(c0+u*y+n*d); yc=(crest-2*SI)/CO; side=[p(yc,2)]
        if lip: side+=[p(YR-.2,2),p(YR-.2,2+E),p(y0+L/2+BOT,2+E),p(y0+L/2+BOT,-2-C),p(YR,-2-C)]
        else: side+=[p((7.8-2*SI)/CO,2)]
        q+= side if s<0 else side[::-1]
    q+=[(edge,crest),(edge,top)]; P(a,q,ST,2)
def tooth(a,tip): h=np.array([-6.9,tip]); P(a,[(-14,-9.5),(-14,-6.9),(-w(-6.9),-6.9),(-w(tip),tip),(w(tip),tip),(w(-6.9),-6.9),(14,-6.9),(14,-9.5)],WH,3)
def note(a,t,xy,xt,c=INK,**k): a.annotate(t,xy,xt,fontsize=k.pop('fs',13),color=c,ha=k.pop('ha','center'),va='center',zorder=20,linespacing=1.35,arrowprops=dict(arrowstyle='-',color=c,lw=1.1),bbox=dict(fc='white',ec='none',pad=1.5,alpha=.92))
f=plt.figure(figsize=(17,15.4),facecolor='white')
f.text(.035,.965,'홈 가운데에 턱을 세우면 롤러가 넘어지지 않는다',fontsize=27,weight='bold',color=INK)
f.text(.035,.94,'추가 부품 없음. 롤러 안쪽 끝 2 mm가 턱 뒤의 좁은 홈에 끼워진다. 휠 320 mm 시제품의 목 단면, 계산값이고 아직 만들어 보지 않았다.',fontsize=14.5,color=MUT)
A=[f.add_axes(r) for r in ((.03,.525,.46,.375),(.51,.525,.46,.375),(.03,.09,.46,.375),(.51,.09,.46,.375))]
def setup(a,t,xl=(-17,17),yl=(-10.8,11.8)): a.set_xlim(*xl); a.set_ylim(*yl); a.set_aspect('equal'); a.axis('off'); a.set_title(t,loc='left',fontsize=17,weight='bold',color=INK)
a=A[0]; setup(a,'지금: 톱니가 없는 구간'); worm(a,0,11.8,0); roller(a,1,11.8,0,BLU)
roller(a,-1,11.8,0,'#f9b99a',5,tilt=np.radians(33),shift=.2,piv=5.7,ec=RED,lw=2)
note(a,'잡아 주는 것이 없어\n가운데로 넘어진다',(-.6,-5.2),(0,-9.0),RED,fs=15); a.text(0,10,'웜',fontsize=15,ha='center',zorder=9)
a=A[1]; setup(a,'턱을 세운 홈: 톱니가 없는 구간'); worm(a,1,L,Y0); roller(a,1,L,Y0,BLU); roller(a,-1,L,Y0,'none',7,tilt=np.radians(2.8),shift=C,piv=YR,ec=RED,lw=1.6,ls='--'); roller(a,-1,L,Y0,ORG)
note(a,'턱',(0,5.6),(0,2.2),INK,fs=17); note(a,'최대로 기울어도 약 3°\n(바깥 끝이 0.6 mm 움직임)',(-4.2,-5.0),(0,-9.2),RED,fs=14); a.text(0,10,'웜',fontsize=15,ha='center',zorder=9)
a=A[2]; setup(a,'턱을 세운 홈: 톱니가 물린 구간'); worm(a,1,L,Y0); tip=4.54; tooth(a,tip); roller(a,1,L,Y0,BLU); roller(a,-1,L,Y0,ORG); a.text(0,10,'웜',fontsize=15,ha='center',zorder=9); a.text(0,-3,'휠 톱니',fontsize=15,ha='center',zorder=9)
note(a,'톱니 끝을\n약 2 mm 낮춘다',(0,tip),(0,1.2),INK,fs=13); a.plot([-w(6.6),w(6.6)],[6.6,6.6],color='#7aa5d8',lw=0); note(a,'롤러 4 × 13.8 mm\n(지금 11.8보다 2 mm 김)',(7.3,-3.2),(12.6,-8.6),BLU,fs=14)
a=A[3]; setup(a,'턱 확대와 치수 (mm)',(-6.6,3.9),(2.2,9.2)); worm(a,1,L,Y0); tooth(a,tip); roller(a,1,L,Y0,BLU,alpha=.95); roller(a,-1,L,Y0,ORG)
u,n=ax_(-1); c0=np.array([-(7.07/2+D/2/CO),0.]); p=lambda y,d: c0+u*y+n*d
def dim(q1,q2,t,at,ha='center'): a.annotate('',q1,q2,arrowprops=dict(arrowstyle='<|-|>',color=INK,lw=1.2,shrinkA=0,shrinkB=0,mutation_scale=12),zorder=15); a.text(*at,t,fontsize=14.5,ha=ha,va='center',zorder=20,linespacing=1.3,bbox=dict(fc='white',ec='none',pad=1.5,alpha=.92))
q1,q2=p(YR,-1.2),p(YR+H,-1.2); dim(q1,q2,'끼움 깊이 2.0',(q1+q2)/2+[-1.55,-.1]); 
note(a,'턱과 롤러 틈 0.05',p(6.9,-2.02),(0.1,8.55),INK,fs=14.5); note(a,'바깥벽은 0.02 더 물린다\n(여기는 힘을 받지 않음)',p(7.3,2.0),(-4.75,8.65),INK,fs=13.5)
dim((-.6,tip),(-.6,YR*CO-.57),'0.4 이상',(-.6,3.85)); dim((-w(5.05)+.12,5.75),(w(5.05)-.12,5.75),'턱 폭 약 4',(0,6.15)); note(a,'롤러 끝과 홈 바닥 틈 0.2',p(Y0+L/2+.1,0.6),(-4.8,2.75),INK,fs=13.5) if 0 else None
f.text(.035,.048,'계산함: 턱과 톱니의 간섭, 기우는 각도, 공구가 들어가는지(3차원 형상 두 방법).   가정함: 롤러 모서리 0.2, 마찰.   시험 안 함: 실제 순환, 소음, 닳음.',fontsize=13.5,color=MUT)
f.text(.035,.024,'턱이 막지 못하는 것: 롤러끼리 스치는 것과, 롤러가 진행 방향으로 비뚤어지는 것.',fontsize=13.5,color=RED)
f.savefig('fig1.png',dpi=95)
