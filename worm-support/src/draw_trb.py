"""Two 55200C/55437 tapered roller bearings, O (back-to-back) arrangement, on the 320 mm prototype. Catalogue: d 50.8, D 111.125, T 30.16, B 26.91, C 20.64. Roller 13 x 21.8 ASM. python draw_trb.py font.ttf"""
import os; H=os.path.dirname(os.path.abspath(__file__))
head=open(os.path.join(H,"draw.py")).read().split("# fixed end: ZARN")[0]
head=head.replace("(-112,a-22.5),(170,a-22.5),(170,a+22.5),(-112,a+22.5)","(-150,a-25.4),(172,a-25.4),(172,a+25.4),(-150,a+25.4)").replace("R(46,60,22.5,49,CAP,3); R(-60,-46,22.5,49,CAP,3)","R(46,60,25.4,49,CAP,3); R(-60,-46,25.4,49,CAP,3)").replace("(-half+.6,a-24),2*half-1.2,48","(-half+.6,a-27),2*half-1.2,54")
exec(head)
import math
al=math.radians(30.4); be=math.radians(4.); x1,T,Bw,C,Ro,ri=91.,30.16,26.91,20.64,55.56,25.4; xm,rm=104.2,40.8; Dw,Lw=12.,19.5
ax=al-be; u=np.array([math.cos(ax),math.sin(ax)]); n=np.array([-math.sin(ax),math.cos(ax)])
c=np.array([xm,rm]); big,small=Dw/2+Lw/2*math.tan(be),Dw/2-Lw/2*math.tan(be)
roll=[c-u*Lw/2+n*small,c+u*Lw/2+n*big,c+u*Lw/2-n*big,c-u*Lw/2-n*small]
line=lambda p,q,x: p[1]+(q[1]-p[1])*(x-p[0])/(q[0]-p[0])
cup=[(x1,Ro),(x1+C,Ro),(x1+C,line(roll[0],roll[1],x1+C)),(x1,line(roll[0],roll[1],x1))]
cx0,cx1=x1+T-Bw,x1+T; a0,a1=roll[3],roll[2]
cone=[(cx0,ri),(cx1,ri),(cx1,a1[1]+5.5),(a1[0]+.6+2.2,a1[1]+5.5),(a1[0]+.2,a1[1]),(a0[0],a0[1]),(cx0,a0[1]+.6)]
hous=[(85,46),(x1,46),(x1,Ro),(x1+C,Ro),(x1+C,84),(100,84),(100,68),(85,68)]; low_=[(85,46),(x1,46),(x1,Ro),(x1+C,Ro),(x1+C,72),(100,70),(85,62.5)]
cov=[(x1+C,57),(x1+C+8,57),(x1+C+8,38),(x1+C+8+12,38)]
for sx in (-1,1):
    for sy in (-1,1):
        m=lambda q: [(sx*x,a+sy*y) for x,y in q]
        P(m(hous if sy>0 else low_),HO,2.2); P(m(cup),BR,6); P(m(cone),BR,6); P(m(roll),RO,7); P(m([(cx1,ri),(cx1+22,ri),(cx1+22,36),(cx1,36)]),NU,6)
A.axhline(a,color=MUT,lw=.7,ls=(0,(10,3,2,3)),zorder=11)
dim((x1,296),(x1+T,296),"30.2",[((x1,a+Ro),(x1,299)),((x1+T,a+40),(x1+T,299))]); dim((-106,308),(106,308),"받침 사이 약 212",[((-106,a+Ro),(-106,311)),((106,a+Ro),(106,311))])
dim((158,a-Ro),(158,a+Ro),"Ø111.1",[((x1+C,a-Ro),(161,a-Ro)),((x1+C,a+Ro),(161,a+Ro))]); dim((-146,a-ri),(-146,a+ri),"Ø50.8")
for s,xy,xt in (("1",(-20,238),(-20,276)),("2",(0,125),(24,120)),("3",(53,240),(50,274)),("4",(xm,a+rm),(76,268)),("5",(cx1+12,a+31),(142,268)),("6",(105,278),(134,284))): num(s,xy,xt)
ap=(81/2)/math.tan(al)
A.set_xlim(-166,180); A.set_ylim(108,314); A.set_aspect("equal"); A.axis("off")
f.text(.03,.95,"고하중 테이퍼롤러 배치: 55200C/55437 두 개, 등을 맞댄 O 배열",fontsize=17)
f.text(.03,.105,"1 웜     2 휠     3 끝단 캡     4 테이퍼롤러 55200C/55437 (NTN 표기: 침탄강)     5 로크너트 M50     6 하우징 끝판",fontsize=12)
f.text(.03,.035,"단위 mm. 휠 320 mm 시제품에 그렸다. 휠 420 mm에서는 같은 배열에 78215C/78551(53.975 × 140.03 × 36.5)을 쓴다.\n롤러 크기, 하우징, 너트는 가정이다. 너트 하나로 예압을 맞추고 다른 하나는 고정한다. 하우징 아래쪽은 휠에 닿지 않게 깎았다. 덮개와 실은 그리지 않았다.",fontsize=10.5,color=MUT,linespacing=1.7)
f.savefig(os.path.join(H,"..","테이퍼롤러_O배열_단면.png"),dpi=130)
print("clearance to 160 mm radius:",[round(math.hypot(x,200-y)-160,1) for x,y in ((85,62.5),(100,70),(x1+C,72))],"roller Lwe drawn",Lw)
