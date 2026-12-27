"""Control for the mesh check, near the throat only so that it is quick: the lowered tooth must not overlap the ridge, a tooth 0.9 mm higher must."""
from cadcheck import *
import cadlip,os
if not os.path.exists('cad/wheel_bad.brep'):
    old=cadlip.tip; cadlip.tip=lambda F,cl,z,**k: old(F,-.5,z); s0=cadlip.save; cadlip.save=lambda s,f: s0(s,'cad/wheel_bad.brep'); cadlip.build_wheel()
box=BRepPrimAPI_MakeBox(gp_Pnt(-7,-54,-4),gp_Pnt(7,-40,4)).Shape(); p0=np.radians(30.)
S=boole(BRepAlgoAPI_Common,moved(solids(load('cad/worm.brep'))[0],turn(AX,p0)),box)
t=gp_Trsf(); t.SetTranslation(gp_Vec(0,-200,0)); t.Multiply(turn(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)),-p0/20))
for f in ('wheel','wheel_bad'): w=boole(BRepAlgoAPI_Common,moved(solids(load('cad/%s.brep'%f))[0],t),box); print(f,'pieces mm3',round(props(S)),round(props(w)),'overlap mm3 %.3f'%props(boole(BRepAlgoAPI_Common,S,w)),flush=True)
