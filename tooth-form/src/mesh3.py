import pickle,sys; from view import *
from vtk.util.numpy_support import vtk_to_numpy
def cache(n,d=.05,a=.2):
    import os; f=f'out/{n}.vtp'
    if not os.path.exists(f): p=poly(load(f'out/{n}.brep'),d,a); w=vtk.vtkXMLPolyDataWriter(); w.SetFileName(f); w.SetInputData(p); w.Write()
    r=vtk.vtkXMLPolyDataReader(); r.SetFileName(f); r.Update(); return r.GetOutput()
def xf(P,m4):
    t=vtk.vtkTransform(); t.SetMatrix(m4); F=vtk.vtkTransformPolyDataFilter(); F.SetInputData(P); F.SetTransform(t); F.Update(); return F.GetOutput()
def section(P,o,n):
    pl=vtk.vtkPlane(); pl.SetOrigin(*o); pl.SetNormal(*n); c=vtk.vtkCutter(); cl=vtk.vtkCleanPolyData(); cl.SetInputData(P); c.SetInputConnection(cl.GetOutputPort()); c.SetCutFunction(pl); s=vtk.vtkStripper(); s.SetInputConnection(c.GetOutputPort()); s.SetMaximumLength(100000); s.JoinContiguousSegmentsOn(); s.Update(); q=s.GetOutput(); X=vtk_to_numpy(q.GetPoints().GetData()); L=vtk_to_numpy(q.GetLines().GetData()); out=[];k=0
    while k<len(L): out.append(X[L[k+1:k+1+L[k]]]); k+=1+L[k]
    return out
