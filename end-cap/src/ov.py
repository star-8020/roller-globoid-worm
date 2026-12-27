from chk import *
from OCP.Bnd import Bnd_Box; from OCP.BRepBndLib import BRepBndLib
K=boole(BRepAlgoAPI_Common,load(O+'cap.brep'),boole(BRepAlgoAPI_Common,load(O+'worm.brep'),ring(30.,47.,.01,75.)))
for s in solids(K):
    V=np.array([[p.X(),p.Y(),p.Z()] for p in (BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)) for v in shapes(s,TopAbs_VERTEX))]); x,r,f=cyl(V); print(round(props(s),4),'x',x.min().round(2),x.max().round(2),'r',r.min().round(2),r.max().round(2),'phi',np.degrees(f).min().round(1),np.degrees(f).max().round(1))
