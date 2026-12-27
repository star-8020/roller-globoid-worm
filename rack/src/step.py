"""STEP file: rack, worm and all rollers on the track, named and coloured."""
from build import *
wm,rk=load('worm.brep'),load('rack.brep'); D=Doc('rack'); a=D.asm('roller-worm-rack'); D.put(a,D.part(rk,'rack',(.45,.55,.68)),'rack'); D.put(a,D.part(wm,'worm',(.80,.80,.82)),'worm')
c=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0,0,-f.L/2),gp_Dir(0,0,1)),R,f.L).Shape(); r1=D.part(c,'roller 4x11.8 in the rack',(.90,.35,.10)); r0=D.part(c,'roller 4x11.8',(.62,.62,.64)); n=0
for y in [y for x in rows() for y in x]:
    A,d,_=axis(f,*y[:2]); A=A+np.array([y[2],0,0]); t=gp_Trsf(); t.SetTransformation(gp_Ax3(gp_Pnt(*map(float,A)),gp_Dir(*map(float,d))),gp_Ax3(gp_Pnt(0,0,0),gp_Dir(0,0,1))); D.put(a,r1 if onrack(y[0]) else r0,f'roller {n}',t); n+=1
D.write('../roller-worm-rack.step'); steprep('../roller-worm-rack.step'); print(n,'rollers')
