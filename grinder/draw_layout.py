"""Layout of the simple geared grinder, Korean labels. python draw_layout.py out.png"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon, Arc, Wedge
plt.rcParams["font.family"]="NanumGothic"; plt.rcParams["axes.unicode_minus"]=False
ST,BL,OR,GR,YE,LI="#d9e0e8","#2b7bdc","#f0722b","#cfe6d3","#f1d9a0","#222222"
fig=plt.figure(figsize=(19,15.6)); fig.text(.03,.972,"롤러 웜 간이 연삭기: 기계적 20:1로 웜과 휠을 한 기계에서 간다",fontsize=21,weight="bold"); fig.text(.03,.95,"개념도. 단위 mm. 받침대, 덮개, 베어링 자리는 어림한 크기이고, 축 사이 200 mm와 20:1만 정해진 값이다.",fontsize=12.5,color="#555")
def ax(r,t,xl,yl):
    a=fig.add_axes(r); a.set_aspect("equal"); a.set_xlim(*xl); a.set_ylim(*yl); a.axis("off"); a.set_title(t,loc="left",fontsize=15,weight="bold"); return a
def box(a,x0,y0,x1,y1,c=ST,z=2,**k): a.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,fc=c,ec=LI,lw=1.1,zorder=z,**k))
def poly(a,p,c=ST,z=3,**k): a.add_patch(Polygon(p,closed=True,fc=c,ec=LI,lw=1.1,zorder=z,**k))
def num(a,n,xy,at):
    a.annotate("",xy=xy,xytext=at,arrowprops=dict(arrowstyle="-",color="#555",lw=.9),zorder=20); a.add_patch(Circle(at,13,fc="white",ec="#333",lw=1,zorder=21)); a.text(*at,str(n),ha="center",va="center",fontsize=11.5,zorder=22)
def bar(p,d,n,l0,l1,w): p,d,n=map(np.array,(p,d,n)); return [p+d*l0+n*w,p+d*l1+n*w,p+d*l1-n*w,p+d*l0-n*w]
def base(a):
    box(a,-330,-295,330,-190,"#e9e9e9",1); a.text(-315,-245,"받침대 (석정반 또는 에폭시 그라나이트)",fontsize=11,va="center",zorder=5)
    box(a,-75,-190,75,-140,ST); box(a,-90,-140,90,-128,YE,3); box(a,-60,-128,60,-70,ST)
    box(a,-105,-122,105,-92,GR,4)
def drumshaft(a):
    a.add_patch(Circle((200,-105),75,fc="none",ec="#777",lw=1.4,ls=(0,(6,3)),zorder=4)); a.add_patch(Circle((200,0),30,fc="none",ec="#777",lw=1.4,ls=(0,(6,3)),zorder=12))
    a.add_patch(Circle((200,-105),37.5,fc=OR,ec=LI,lw=1.1,alpha=.55,zorder=5)); a.add_patch(Circle((200,-105),14,fc=ST,ec=LI,zorder=6))
    a.plot([0,200],[-67.5,-67.5],color=BL,lw=2.2,zorder=7); a.plot([0,200],[-142.5,-142.5],color=BL,lw=2.2,ls=(0,(5,2)),zorder=7)
def ballplate(a):
    box(a,-140,-70,140,-54,ST,5); box(a,-140,-44,140,-28,ST,5)
    for x in (-127,127): a.add_patch(Circle((x,-49),9,fc="white",ec=LI,zorder=6))
# ---- 1 worm grinding, side view
a=ax([.02,.50,.46,.42],"① 웜을 갈 때 (옆에서 본 모습)",(-345,375),(-300,215)); base(a); drumshaft(a); ballplate(a)
a.plot([0,0],[-290,120],color="#999",lw=.9,ls="-."); box(a,-95,-28,95,-16,ST,5); box(a,-60,-16,60,-12,ST,5)
box(a,-55,-12,118,12,"#c8ced6",7); poly(a,[(118,-8),(128,-5),(128,5),(118,8)],"#c8ced6",7); box(a,128,-3,140,3,"#eee",8); box(a,140,-4,154,4,OR,8); box(a,-40,-28,-20,16,GR,6); box(a,70,-28,90,16,GR,6)
a.add_patch(Circle((200,0),57.9,fc=ST,ec=LI,lw=1.2,zorder=6)); a.add_patch(Circle((200,0),45,fc="none",ec="#888",lw=.8,ls="--",zorder=7)); a.add_patch(Circle((200,0),22.5,fc="#eef2f6",ec=LI,zorder=8)); a.plot(200,0,"+",color=LI,ms=12,zorder=13)
a.annotate("",xy=(0,100),xytext=(200,100),arrowprops=dict(arrowstyle="<->",lw=1.1)); a.plot([200,200],[0,110],color="#999",lw=.8); a.text(100,106,"축 사이 200",ha="center",fontsize=12)
a.add_patch(Arc((200,0),160,160,theta1=20,theta2=95,lw=1.6,color=OR)); a.text(262,78,"웜 20바퀴",fontsize=12,color=OR); a.add_patch(Arc((0,125),70,18,theta1=190,theta2=510,lw=1.6,color=OR)); a.text(-40,140,"선회축 1바퀴",fontsize=12,color=OR)
num(a,1,(-80,-134),(-190,-150)); num(a,2,(-127,-49),(-215,-45)); num(a,3,(-98,-107),(-245,-100)); num(a,4,(150,-142.5),(110,-215)); num(a,5,(222,-118),(312,-160)); num(a,6,(271,-80),(325,-60)); num(a,7,(-45,8),(-120,50)); num(a,8,(148,3),(150,55)); num(a,9,(245,30),(305,30))
# ---- 2 wheel grinding, side view
a=ax([.50,.50,.46,.42],"② 휠의 이를 갈 때 (옆에서 본 모습)",(-345,375),(-300,215)); base(a); drumshaft(a); ballplate(a)
a.plot([0,0],[-290,120],color="#999",lw=.9,ls="-.")
t=np.linspace(-.57,.57,40); arc=[(200-45.4*np.cos(x),45.4*np.sin(x)) for x in t if abs(45.4*np.sin(x))<=28]; box(a,-105,-28,-60,28,"#cfe0f7",6)
poly(a,[(105,-28)]+[(200-np.sqrt(45.4**2-z*z),z) for z in np.linspace(-24.4,24.4,30)]+[(105,28)],"#cfe0f7",6)
al=np.radians(28); d=np.array([np.cos(al),np.sin(al)]); n=np.array([-d[1],d[0]]); c=np.array([200.,0.])
for ang,alp in ((-40,.18),(28,1.)):
    r=np.radians(ang); d=np.array([-np.cos(r),-np.sin(r)]); n=np.array([-d[1],d[0]]); k=dict(alpha=alp)
    poly(a,bar(c,d,n,-128,40,12.5),"#c8ced6",9,**k); poly(a,bar(c,d,n,40,46,3),"#eee",9,**k); poly(a,bar(c,d,n,46,59,4),OR,9,**k); poly(a,bar(c,d,n,-70,-48,24),GR,8,**k); poly(a,bar(c,d,n,-22,22,19),GR,8,**k)
a.plot(200,0,"+",color=LI,ms=12,zorder=13); a.add_patch(Arc((200,0),330,330,theta1=-36,theta2=42,lw=1.6,color=OR)); a.text(262,175,"±40°만 까딱인다",ha="center",fontsize=12,color=OR)
a.text(-82,45,"휠",fontsize=12.5,ha="center"); num(a,10,(258,48),(325,110)); num(a,8,(152,-24),(150,62)); num(a,2,(-127,-49),(-215,-45)); num(a,11,(-60,0),(-190,40))
# ---- 3 top view
a=ax([.02,.02,.50,.44],"③ 위에서 본 모습 (웜을 갈 때)",(-390,390),(-330,300)); box(a,-370,-320,370,285,"#f3f3f3",0)
R=300
for sgn in (1,-1):
    th=np.radians(np.linspace(-38,20,40)); o=[(sgn*R*np.cos(x),R*np.sin(x)) for x in th]; i_=[(sgn*(R-28)*np.cos(x),(R-28)*np.sin(x)) for x in th[::-1]]; poly(a,o+i_,GR,3)
    poly(a,[(sgn*(R-27),-35),(sgn*(R-27),25),(sgn*95,40),(sgn*95,-40)],GR,2)
    tt=np.radians(np.linspace(-34,0,30)); a.plot(sgn*(R+2)*np.cos(tt),(R+2)*np.sin(tt),color=BL,lw=3,zorder=6); a.plot([sgn*(R+2)]*2,[0,200],color=BL,lw=3,zorder=6,ls="-" if sgn>0 else (0,(4,1.5)))
    box(a,sgn*302-9,162.5,sgn*302+9,237.5,OR,7); box(a,sgn*250-14,170,sgn*250+14,230,"#ddd",8)
box(a,-330,191,-119,209,"#e3e3e3",5); box(a,119,191,330,209,"#e3e3e3",5)
a.add_patch(Circle((0,0),140,fc=ST,ec=LI,lw=1.1,zorder=4)); 
for k in range(40): a.add_patch(Circle((127.5*np.cos(np.radians(9*k)),127.5*np.sin(np.radians(9*k))),9.5,fc="white",ec="#777",lw=.7,zorder=5))
x=np.linspace(-46,46,40); up=200+(200-np.sqrt(142.1**2-x**2)); lo=np.sqrt(142.1**2-x**2); poly(a,list(zip(x,lo))+list(zip(x[::-1],up[::-1])),ST,10); box(a,-119,177.5,119,222.5,"#eef2f6",9)
for s in (1,-1): poly(a,[(s*112,200),(s*134,190),(s*178,190),(s*178,210),(s*134,210)],"#aaa",11); box(a,min(s*178,s*214),176,max(s*178,s*214),224,"#ddd",8)
q=np.radians(-15.85); 
for ang,alp in ((-16,.16),(0,1.)):
    r=np.radians(ang); P=148*np.array([np.sin(r),np.cos(r)]); u=np.array([np.sin(q+r),np.cos(q+r)]); n=np.array([u[1],-u[0]]); P=P-n*2; k=dict(alpha=alp)
    poly(a,bar(P,u,n,-190,-14,12.5),"#c8ced6",12,**k); poly(a,bar(P,u,n,-14,-6,3),"#eee",12,**k); poly(a,bar(P,u,n,-6,7,4),OR,12,**k)
a.add_patch(Rectangle((146,170),12,60,fc="#bbb",ec=LI,zorder=12)); a.add_patch(Rectangle((146,125),12,150,fc="none",ec="#777",lw=1.3,ls=(0,(5,3)),zorder=12))
a.plot(0,0,"+",color=LI,ms=13,zorder=14); a.annotate("",xy=(0,-215),xytext=(300,-215),arrowprops=dict(arrowstyle="<->",lw=1.1)); a.text(150,-207,"띠 반경 300",ha="center",fontsize=12)
a.add_patch(Arc((0,0),420,420,theta1=250,theta2=290,lw=1.6,color=OR)); a.text(0,-235,"±18°",ha="center",fontsize=12,color=OR)
num(a,1,(0,-60),(-60,-185)); num(a,2,(-90,-90),(-150,-160)); num(a,3,(-285,-70),(-215,-110)); num(a,4,(302,90),(345,80)); num(a,5,(306,225),(350,262)); num(a,6,(152,262),(200,268)); num(a,7,(35,20),(95,60)); num(a,9,(20,235),(20,272)); num(a,12,(-196,215),(-196,262)); num(a,13,(152,175),(205,130))
# ---- 4 pin places
for j,(Q,col) in enumerate(((15,OR),(10.5,"#f59a66"),(6,"#f9c6a8"))):
    a=ax([.555+.145*j,.265,.14,.17],"",(-19,19),(-17,21)); r=np.radians(Q); P=148*np.array([np.sin(r),np.cos(r)]); tc=r-(3.51+2.08)/148
    for k in range(-2,3):
        e=tc+k*np.pi/20; c0,s0=np.cos(e),np.sin(e); poly(a,[(x*c0+y*s0-P[0],y*c0-x*s0-P[1]) for x,y in ((-5.43,141.4),(-3.51,148),(-1.65,154.6),(1.65,154.6),(3.51,148),(5.43,141.4))],"#cfe0f7",3)
    th=np.linspace(-.4,.6,80); a.fill_between(141.6*np.sin(th)-P[0],-17,141.6*np.cos(th)-P[1],color="#cfe0f7",zorder=2,lw=0)
    tl=np.radians(Q-15.87); u=np.array([np.sin(tl),np.cos(tl)]); n=np.array([u[1],-u[0]]); C=n*2; poly(a,bar(C,u,n,-6.8,6,4),col,6); poly(a,bar(C,u,n,6,12,3),"#eee",6); poly(a,bar(C,u,n,12,30,9),"#c8ced6",5)
    a.text(0,-14.5,f"{j+1}번 자리: {Q:g}°",ha="center",fontsize=12.5,color="#b5480f",zorder=9)
fig.text(.555,.452,"④ 휠 옆면 하나를 갈 때 숫돌의 세 자리 (위에서 본 모습)",fontsize=15,weight="bold")
fig.text(.555,.247,"각도는 웜 축에 내린 수선에서 잰 숫돌의 자리. 1번이 거의 다 깎고 2, 3번은 최대 0.023 mm 남은 띠를 걷어 낸다.",fontsize=11,color="#444")
leg=["1 선회축: 정밀 크로스 롤러 베어링 1개","2 볼 분할판: 같은 볼 40개를 맞댄 고리. 한 칸 9° = 이 하나","3 띠 부채판: 반경 300 mm, 선회축에 고정","4 강철 띠 2개: 10 × 0.1 mm, 서로 반대로 당긴다","5 드럼 2개와 드럼 축: 반경 37.5 mm (부채판과 8:1)","6 연삭 스퍼 기어 한 쌍: 24:60 (2.5:1). 8 × 2.5 = 20","7 고속 스핀들: 지름 25 mm","8 CBN 핀 숫돌: 지름 8 mm","9 웜: 고정 센터 두 개 사이에서 돈다","10 까딱이: 웜 대신 센터 사이에 끼우고 같은 스핀들을 단다","11 휠: 볼 분할판 위에 고정","12 고정 센터와 심압대","13 절입 나사: 기어와 웜 사이의 각도를 민다. 0.01 mm 밀면 0.0012 mm 깎인다"]
for i,t in enumerate(leg): fig.text(.555,.224-i*.0162,t,fontsize=11.6)
fig.savefig(sys.argv[1],dpi=110); print("ok")
