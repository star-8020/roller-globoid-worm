import vtk; from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from view import poly
import numpy as np
def closed(s,d=.02,a=.12): c=vtk.vtkCleanPolyData(); c.SetInputData(poly(s,d,a)); c.Update(); return c.GetOutput()
def inside(P,X):
    p=vtk.vtkPoints(); p.SetData(numpy_to_vtk(np.asarray(X,float),deep=1)); q=vtk.vtkPolyData(); q.SetPoints(p); e=vtk.vtkSelectEnclosedPoints(); e.SetInputData(q); e.SetSurfaceData(P); e.SetTolerance(1e-7); e.Update(); return vtk_to_numpy(e.GetOutput().GetPointData().GetArray('SelectedPoints'))>0
