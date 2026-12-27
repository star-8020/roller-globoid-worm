"""Rendered views (vtk)."""
from build import *; import vtk
from OCP.BRepMesh import BRepMesh_IncrementalMesh; from OCP.StlAPI import StlAPI_Writer
def poly(s,n):
    BRepMesh_IncrementalMesh(s,.04,False,.15,True); w=StlAPI_Writer(); w.ASCIIMode=False; w.Write(s,f'/tmp/{n}.stl'); r=vtk.vtkSTLReader(); r.SetFileName(f'/tmp/{n}.stl'); q=vtk.vtkPolyDataNormals(); q.SetInputConnection(r.GetOutputPort()); q.SetFeatureAngle(28); q.Update(); return q.GetOutput()
def actor(P,c,z=0.,op=1.,x=0.,clip=None):
    m=vtk.vtkPolyDataMapper()
    if clip: pl=vtk.vtkPlane(); pl.SetOrigin(*clip[0]); pl.SetNormal(*clip[1]); k=vtk.vtkClipPolyData(); k.SetInputData(P); k.SetClipFunction(pl); m.SetInputConnection(k.GetOutputPort())
    else: m.SetInputData(P)
    m.ScalarVisibilityOff(); a=vtk.vtkActor(); a.SetMapper(m); a.SetPosition(x,0,z); q=a.GetProperty(); q.SetColor(*c); q.SetSpecular(.35); q.SetSpecularPower(30); q.SetAmbient(.18); q.SetDiffuse(.8); q.SetOpacity(op); return a
def cylp(A,d):
    c=vtk.vtkCylinderSource(); c.SetRadius(R); c.SetHeight(f.L); c.SetResolution(28); T=vtk.vtkTransform(); T.Translate(*map(float,A)); u=np.array([0,1.,0]); a=np.cross(u,d); s=np.linalg.norm(a); T.RotateWXYZ(float(np.degrees(np.arctan2(s,d[1]))),*map(float,a/s)); F=vtk.vtkTransformPolyDataFilter(); F.SetInputConnection(c.GetOutputPort()); F.SetTransform(T); n=vtk.vtkPolyDataNormals(); n.SetInputConnection(F.GetOutputPort()); n.SetFeatureAngle(40); n.Update(); return n.GetOutput()
def shot(acts,cam,foc,scale,fn,size=(1500,950)):
    r=vtk.vtkRenderer(); r.SetBackground(1,1,1); [r.AddActor(a) for a in acts]; w=vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetMultiSamples(8); w.SetSize(*size); w.AddRenderer(r); c=r.GetActiveCamera(); c.SetFocalPoint(*foc); c.SetPosition(*[foc[i]+cam[i] for i in range(3)]); c.SetViewUp(0,0,1); c.ParallelProjectionOn(); c.SetParallelScale(scale); r.ResetCameraClippingRange(); r.RemoveAllLights(); lk=vtk.vtkLightKit(); lk.AddLightsToRenderer(r); w.Render(); g=vtk.vtkWindowToImageFilter(); g.SetInput(w); g.ReadFrontBufferOff(); g.Update(); p=vtk.vtkPNGWriter(); p.SetFileName(fn); p.SetInputConnection(g.GetOutputPort()); p.Write()
wm,rk=poly(load('worm.brep'),'w'),poly(load('rack.brep'),'r'); STEEL,RACK,HOT,COLD=(.80,.81,.84),(.42,.55,.72),(.93,.36,.08),(.66,.66,.64)
rol=[(cylp(axis(f,*y[:2])[0]+np.array([y[2],0,0]),axis(f,*y[:2])[1]),onrack(y[0])) for x in rows() for y in x]
app=lambda s: (lambda a:(([a.AddInputData(p) for p,h in rol if h==s],a.Update()),a.GetOutput())[1])(vtk.vtkAppendPolyData()); hot,cold=app(True),app(False)
Z=78
if __name__=='__main__':
    shot([actor(rk,RACK),actor(wm,STEEL,Z),actor(hot,HOT,Z),actor(cold,COLD,Z)],(300,-420,190),(0,0,22),118,'/tmp/v2.png',(1300,1250))
    shot([actor(rk,RACK),actor(hot,HOT)],(260,-330,400),(0,0,-46),108,'/tmp/v4.png',(1300,1250))
