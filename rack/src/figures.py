"""Two pictures for the text (labels in Korean and English)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle,Circle
from geom import *; import build as B
plt.rcParams.update({'font.family':'NanumGothic','font.size':12,'axes.unicode_minus':False}); f=Form(); RACK,WORM,HOT,COLD,INK='#8ea9c9','#d6d8dd','#ec5c14','#b9b9b4','#222222'
def fig1():
    a,b=plt.imread('/tmp/v2.png'),plt.imread('/tmp/v4.png'); F,ax=plt.subplots(1,2,figsize=(15,7.6))
    for x,i,t in ((ax[0],a,'웜(롤러 포함)을 위에서 그대로 내려 끼운다\nThe worm, with its rollers, is lowered straight in'),(ax[1],b,'웜을 지우고 본 랙과 롤러: 양쪽 옆면에 한 줄씩\nRack and rollers with the worm hidden: one row on each flank')): x.imshow(i); x.axis('off'); x.set_title(t,fontsize=14,color=INK)
    ax[0].annotate('',(640,800),(640,690),arrowprops=dict(arrowstyle='-|>',lw=3,color=INK)); 
    F.text(.5,.02,'주황: 랙에 닿아 힘을 받을 수 있는 롤러 / 회색: 돌아가는 중인 롤러      Orange: rollers on the rack / grey: rollers on the way round',ha='center',fontsize=12.5); F.subplots_adjust(0.01,.06,.99,.9,.02); F.savefig('../rack_and_worm.png',dpi=110); plt.close(F)
def fig2():
    F=plt.figure(figsize=(17,6.4)); g=F.add_gridspec(1,3,width_ratios=[1.15,1.45,.95],wspace=.2)
    x=F.add_subplot(g[0]); W=B.W/2; r1=B.RR; zt=B.ZT; a=np.arccos(-zt/r1); th=np.linspace(-a,a,80)
    x.add_patch(Polygon(np.r_[[(-W,B.ZB),(-W,zt)],np.c_[r1*np.sin(th),-r1*np.cos(th)],[(W,zt),(W,B.ZB)]],fc=RACK,ec=INK,lw=1)); a2=np.arccos(-zt/B.RT); t2=np.linspace(-a2,a2,60); x.add_patch(Polygon(np.r_[np.c_[r1*np.sin(th),-r1*np.cos(th)],np.c_[B.RT*np.sin(t2),-B.RT*np.cos(t2)][::-1]],fc='#b9cbe0',ec=INK,lw=.8))
    x.add_patch(Circle((0,0),B.RC,fc=WORM,ec=INK,lw=1)); da=pitch(f)*np.cos(f.lam)/f.rho
    for k in range(-26,27):
        A=k*da
        if abs(A)>np.pi-.06: continue
        c=np.array([np.sin(A),-np.cos(A)]); n=np.array([c[1],-c[0]]); q=[c*(f.rho+s*f.h)+n*u*2 for s,u in ((-1,-1),(1,-1),(1,1),(-1,1))]; x.add_patch(Polygon(q,fc=HOT if abs(A)<=np.radians(45) else COLD,ec=INK,lw=.5))
    for k in range(4):
        t=k*np.pi/2+.4; e=np.array([np.cos(t),np.sin(t)]); n=np.array([-e[1],e[0]]); x.add_patch(Polygon([e*r+n*u for r,u in ((17.4,-2.1),(29.6,-2.1),(29.6,2.1),(17.4,2.1))],fc='white',ec=INK,lw=.8))
    for s in (-1,1): x.plot([0,s*62*np.sin(np.pi/4)],[0,-62*np.cos(np.pi/4)],'--',c=INK,lw=1)
    x.text(0,-15.5,'90°',ha='center',fontsize=13); x.text(0,-61,'랙 / rack 84 × 48 mm',ha='center'); x.text(-2,5,'웜 / worm',ha='center',fontsize=10.5); x.annotate('회수 홈\nreturn slot',(-24,-9.5),(-64,2),fontsize=10.5,ha='center',arrowprops=dict(arrowstyle='-',lw=.8)); x.annotate('',(57,12),(57,38),arrowprops=dict(arrowstyle='-|>',lw=2.5,color=INK)); x.text(57,40,'위에서 조립\nlowered in',ha='center',fontsize=11)
    x.set_xlim(-76,76); x.set_ylim(-76,56); x.set_aspect('equal'); x.axis('off'); x.set_title('앞에서 본 모습: 이 하나에 롤러 13개\nEnd view: 13 rollers on one tooth',fontsize=13)
    x=F.add_subplot(g[1]); r=np.linspace(B.RT,B.RR,20); w=B.profile('rack',r); P=f.P; x.add_patch(Rectangle((-40,-62),80,62-B.RR,fc=RACK,ec='none')); rw=np.linspace(B.RC,B.RO,20); ww=B.profile('worm',rw); x.add_patch(Rectangle((-40,-B.RC),80,14,fc=WORM,ec='none'))
    for k in range(-2,3): x.add_patch(Polygon(np.r_[np.c_[w+k*P,-r],np.c_[-w+k*P,-r][::-1]],fc=RACK,ec='none')); x.add_patch(Polygon(np.r_[np.c_[ww+k*P,-rw],np.c_[P-ww+k*P,-rw][::-1]],fc=WORM,ec='none')); x.plot(w+k*P,-r,c=INK,lw=1); x.plot(-w+k*P,-r,c=INK,lw=1); x.plot(ww+k*P,-rw,c=INK,lw=1); x.plot(P-ww+k*P,-rw,c=INK,lw=1); x.plot([ww[-1]+k*P,P-ww[-1]+k*P],[-B.RO]*2,c=INK,lw=1); x.plot([-ww[0]+k*P,ww[0]+k*P],[-B.RC]*2,c=INK,lw=1); x.plot([-w[0]+k*P,w[0]+k*P],[-B.RT]*2,c=INK,lw=1); x.plot([w[-1]+k*P,P-w[-1]+k*P],[-B.RR]*2,c=INK,lw=1)
    bb=np.radians(f.beta)
    for k in range(-2,3):
        for s in (1,-1):
            A,_,_=axis(f,0.,s); c=np.array([A[0]+k*P,-f.rho]); d=np.array([s*np.sin(bb)/np.cos(f.lam),-np.cos(bb)]); d/=np.linalg.norm(d); n=np.array([d[1],-d[0]]); q=[c+d*u*5.9+n*v*2/np.cos(f.lam) for u,v in ((-1,-1),(1,-1),(1,1),(-1,1))]; x.add_patch(Polygon(q,fc=HOT if s>0 else '#f6b48c',ec=INK,lw=.8))
    x.text(0,-24.5,'웜 / worm',ha='center'); x.text(0,-55,'랙 / rack',ha='center'); x.set_xlim(-34,34); x.set_ylim(-62,-20); x.set_aspect('equal'); x.axis('off'); x.annotate('',(0,-59),(P,-59),arrowprops=dict(arrowstyle='<|-|>',color=INK)); x.text(P/2,-58.4,'22 mm',ha='center',fontsize=11)
    x.set_title('축을 따라 자른 모습: 진한 줄과 연한 줄이 방향을 하나씩 맡는다\nAxial section: each row carries one direction of load',fontsize=13)
    x=F.add_subplot(g[2]); from flat import flat; b=np.radians(15); s=pitch(f); j=np.arange(-6,7); fine=np.radians(np.linspace(-46,46,1601)); l=np.linspace(-5.2,5.2,41); A,d,_=axis(f,fine,1); n=np.array([np.cos(b)*np.cos(f.lam),-np.cos(b)*np.sin(f.lam),np.sin(b)]); gg=(A[:,None]+l[None,:,None]*d[:,None])@n; gg=gg-gg.min(0); gg-=gg.min(); best=np.interp(j*s*np.cos(f.lam)/f.rho,fine,gg.min(1))*1e3
    x.bar(j,np.maximum(best,.6),color='#6f7b8a',width=.62,label='평평한 옆면 / flat flank'); x.plot(j,np.zeros(13),'o',c=HOT,ms=9,label='오목한 옆면 / concave flank',clip_on=False,zorder=5); x.axhline(12.6,c=INK,ls='--',lw=1.2); x.text(-1.4,60,'점선: 롤러가 눌려\n메우는 양 12.6 μm\ndashed: taken up by\nroller compression',ha='left',fontsize=10,backgroundcolor='white'); x.set_ylim(0,150); x.set_xticks(range(-6,7,2)); x.set_box_aspect(1.05); x.set_xlabel('한 이 옆의 롤러 번호 / roller along one tooth'); x.set_ylabel('가장 가까운 틈, μm / smallest gap, μm'); x.legend(loc='upper center',framealpha=1,edgecolor='none',fontsize=11); x.spines[['top','right']].set_visible(False); x.set_title('롤러와 랙 사이의 틈\nGap between roller and rack',fontsize=13); print('smallest gap, flat flank, um',best.round(1))
    F.savefig('../sections_and_gap.png',dpi=110,bbox_inches='tight')
fig1(); fig2()
