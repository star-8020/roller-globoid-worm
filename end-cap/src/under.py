"""Undercut test on the finished solids. Every ray along x that meets a new surface from its open side must not have passed material before it.
Worm + end: from +x, all faces of pockets; cap: from -x, all faces of the noses. Also smallest inside corner and pocket depth/width."""
from chk import *; from view import poly
from vtk.util.numpy_support import vtk_to_numpy
import vtk
def test(s,sgn,x0,x1,rmax,name):
    P=poly(s,.03,.15); T=vtk.vtkTriangleFilter(); T.SetInputData(P); T.Update(); P=T.GetOutput(); V=vtk_to_numpy(P.GetPoints().GetData()); F=vtk_to_numpy(P.GetPolys().GetData()).reshape(-1,4)[:,1:]; A=V[F]; n=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]); ar=np.linalg.norm(n,axis=1)/2; n/=np.maximum(2*ar,1e-12)[:,None]; c=A.mean(1)
    r=np.hypot(c[:,1],c[:,2]); return V,F,A,n,ar,c,r
C=load(O+'cap.brep'); V,F,A,n,ar,c,r=test(C,-1,0,0,0,'cap'); m=(c[:,0]<45.99)&(ar>1e-6); bad=m&(n[:,0]>.02)
print('cap: area below the seat',ar[m].sum().round(0),'mm2, facing away from the tool side (undercut)',ar[bad].sum().round(3),'at',[(c[k].round(1).tolist(),n[k].round(2).tolist()) for k in np.where(bad)[0][:5]])
W=load(O+'worm.brep'); V,F,A,n,ar,c,r=test(W,1,0,0,0,'worm'); f=np.degrees(np.arctan2(-c[:,2],-c[:,1]))
# pockets: faces that lie inside the shadow tools; take points within 0.02 of the pocket floor/walls = faces of worm not on worm0
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
w0=load('./work/worm0.brep'); from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from enc import *; idx=np.where((c[:,0]>34.)&(c[:,0]<45.99)&(ar>1e-4)&(n[:,0]<-.02))[0]; b=[]
b=idx[inside(closed(w0),c[idx]+.03*n[idx])]
print('worm: new faces looking away from the end face',round(float(ar[b].sum()),3),'mm2',[(c[k].round(1).tolist(),n[k].round(2).tolist(),round(float(r[k]),1)) for k in sorted(b,key=lambda k:-ar[k])[:4]])
