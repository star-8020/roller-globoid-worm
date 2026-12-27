import sys; sys.argv=['x','wheel']
import os; I=os.environ['OPT']=='H'
if I: from boI import *
else: from bo import *
R=np.linspace(-LH-1.2,LH+1.2,13)+f.r2; z=np.linspace(-HW,HW,32); TH=np.array([[float(g.thick(r,zz)) for r in R] for zz in z]); pickle.dump((z,R,TH),open(OD+'thk.pkl','wb')); print(N,'tooth thickness: at z=0 tip..root',TH[16][[12,6,0]].round(1),'thinnest at the face edge',TH[[0,31]][:,[12,6,0]].round(1).tolist())
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
w=load(OD+'worm.brep'); I_=IntCurvesFace_ShapeIntersector(); I_.Load(w,1e-4); sg=1 if I else -1
for r in ([85,91,97] if I else ([74,81,87] if N=='F' else [72,82,92])):
    I_.Perform(gp_Lin(gp_Pnt(-80,sg*r,0),gp_Dir(1,0,0)),0,160); x=np.sort([I_.WParameter(k+1)-80 for k in range(I_.NbPnt())]); print('  worm thread thickness at radius',r,np.diff(x)[::2].round(1),'x',x.round(0))
