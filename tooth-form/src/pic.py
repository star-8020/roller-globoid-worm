import pickle,os,sys; from mesh3 import *; from asm import wheel_tr,turn,AXW,M,P; from OCP.STEPControl import STEPControl_Reader
def rd(f): r=STEPControl_Reader(); r.ReadFile(f); r.TransferRoots(); return r.OneShape()
S='./step-320/'
for n,fn in (('pwheel','wheel-320_pure-motion.step'),('pworm','worm-320_pure-motion.step')):
    if not os.path.exists(f'out/{n}.brep'): save(rd(S+fn),f'out/{n}.brep')
AZ=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)); D2=57.29578
def cyl(p,u,D=4.,L=11.8):
    c=vtk.vtkCylinderSource(); c.SetRadius(D/2); c.SetHeight(L); c.SetResolution(28); c.Update(); u=np.array(u)/np.linalg.norm(u); a=np.cross([0,1.,0],u); s=np.linalg.norm(a); T=vtk.vtkTransform(); T.Translate(*map(float,p)); 
    if s>1e-9: T.RotateWXYZ(float(np.degrees(np.arctan2(s,u[1]))),*map(float,a/s))
    F=vtk.vtkTransformPolyDataFilter(); F.SetInputConnection(c.GetOutputPort()); F.SetTransform(T); N=vtk.vtkPolyDataNormals(); N.SetInputConnection(F.GetOutputPort()); N.SetFeatureAngle(40); F.Update(); N.Update(); return N.GetOutput()
def colour(q): 
    if q<=.05: return (.86,.87,.88)
    a,b=np.array([1,.72,.45]),np.array([.80,.05,.05]); t=min(q/.9,1); return tuple(a*(1-t)+b*t)
def rollers(o,k,Mm,a=200.): Pp,U,q,ff,x=o[k]; ok=ff>.5; X=(Pp.mean(1)-np.array([0,a,0]))@Mm.T; return X[ok],(U@Mm.T)[ok],q[ok],x
