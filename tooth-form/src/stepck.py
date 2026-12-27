from pic2 import *; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
xr=np.radians(24+round((np.degrees(x2)%9+27-24)/.1)*.1-27); print('phase',np.degrees(x2),np.degrees(xr)); Ws=moved(load('out/wheel.brep'),wt(xr+gn)); ws=moved(load('out/worm.brep'),turn(AXW,20*(xr+gn)))
dl=.01255
from verify2 import *
Pp,U_,qq,ff,_=o2[k2]
print('load share | axis-to-tooth, axis-to-worm (mm; 2.000 = touching)')
for p,u,q_ in zip(X2,U2,q2):
    a_,b_=p-4.9*u,p+4.9*u; E_=BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float,a_)),gp_Pnt(*map(float,b_))).Edge(); e1=BRepExtrema_DistShapeShape(E_,Ws); e2=BRepExtrema_DistShapeShape(E_,ws); P1,P2=e1.PointOnShape1(1),e1.PointOnShape2(1); T_=wt(xr+gn).Inverted(); L=P2.Transformed(T_); print(round(float(q_),2),round(e1.Value(),4),round(e2.Value(),4),'along roller %.1f'%((np.array([P1.X(),P1.Y(),P1.Z()])-p)@u),'tooth z %.1f R %.1f'%(L.Z(),np.hypot(L.X(),L.Y())),flush=True)
