"""Checks on the finished solids (run build.py first). Parts: turn | lift | rollers | rlift"""
from build import *; import time
ax=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0)); D=lambda a,b: BRepExtrema_DistShapeShape(a,b).Value()
V=lambda a,b: sum(abs(props(x)) for x in solids(boole(BRepAlgoAPI_Common,a,b)))
def shift(s,x=0,y=0,z=0): t=gp_Trsf(); t.SetTranslation(gp_Vec(float(x),float(y),float(z))); return moved(s,t)
TH=.05                                       # rollers drawn 0.05 mm thinner in radius, so that a touching flank shows as a distance of 50 um
def ln(y): A,d,_=axis(f,*y[:2]); A=A+np.array([y[2],0,0])-5.7*d; return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*map(float,A)),gp_Dir(*map(float,d))),R-TH,11.4).Shape()
wm,rk=load('worm.brep'),load('rack.brep'); part=sys.argv[1]; o=rows()
crop=lambda s,h: boole(BRepAlgoAPI_Common,s,box((-h,-99,-99),(h,99,99)))
if part=='turn':
    # the pair is unchanged by the screw motion except at the worm ends, so three positions are enough
    for a in (.05,.9,2.4): w=moved(wm,turn(ax,a)); r=shift(rk,-p*a); print(f"worm {np.degrees(a):6.1f} deg, rack moved {p*a:.1f} mm: common volume {V(w,r):.4f} mm3",flush=True)
if part=='lift':
    w,r=crop(wm,24),crop(rk,34)
    for z in map(float,sys.argv[2:]): print(f"worm raised {z:5.2f} mm: common volume with rack {V(shift(w,z=z),r):.4f} mm3",flush=True)
if part=='rollers':
    print('rollers on each worm track',[len(x) for x in o],'within the wrap',[sum(onrack(a) for a,_,_ in x) for x in o]); mn=9
    for x in o: c=[roller(*y)[2] for y in x[:9]]; mn=min(mn,min(D(c[i],c[i+1]) for i in range(8)))
    print('least distance between neighbours',round(mn,3))
    B=[(o[0][i],o[1][j]) for i in range(0,len(o[0]),25) for j in range(len(o[1])) if abs(o[0][i][0]-o[1][j][0])<.07]; print('least distance between the two rows of one groove',round(min(D(roller(*a)[2],roller(*b)[2]) for a,b in B),2),flush=True)
if part=='fit':
    rc=crop(rk,30); tst=[y for x in o for y in x if onrack(y[0]) and abs(axis(f,y[0],y[1])[0][0]+y[2])<20][::6]
    dr=np.array([[D(ln(y),rc)-TH,D(ln(y),wm)-TH] for y in tst])*1e3; print('free gap roller to body, um, sample of',len(tst),': rack',dr[:,0].min().round(2),dr[:,0].max().round(2),' worm',dr[:,1].min().round(2),dr[:,1].max().round(2))
if part=='rlift':
    rc=crop(rk,30); L=[y for x in o for y in x if abs((np.degrees(y[0])+180)%360-180)<62 and abs(axis(f,y[0],y[1])[0][0]+y[2])<14]
    for z in map(float,sys.argv[2:]): print(f"worm raised {z:5.2f} mm with its rollers: least gap roller-rack {1e3*(min(D(shift(ln(y),z=z),rc) for y in L)-TH):.1f} um ({len(L)} rollers)",flush=True)
