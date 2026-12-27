import vtk, numpy as np
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopLoc import TopLoc_Location
from solids import *
def poly(s, d=.08, ang=.25):
    BRepMesh_IncrementalMesh(s, d, False, ang, True); V, T_, n = [], [], 0
    for f in shapes(s, TopAbs_FACE):
        L = TopLoc_Location(); t = BRep_Tool.Triangulation_s(TopoDS.Face_s(f), L); tr = L.Transformation()
        if t is None: print('no mesh on a face'); continue
        V += [(lambda q: (q.X(), q.Y(), q.Z()))(t.Node(k).Transformed(tr)) for k in range(1, t.NbNodes()+1)]; rev = f.Orientation() == TopAbs_REVERSED
        for k in range(1, t.NbTriangles()+1): a, b, c = t.Triangle(k).Get(); T_.append((n+a-1, n+(c if rev else b)-1, n+(b if rev else c)-1))
        n += t.NbNodes()
    P = vtk.vtkPolyData(); p = vtk.vtkPoints(); p.SetData(numpy_to_vtk(np.array(V), deep=1)); P.SetPoints(p); c = vtk.vtkCellArray(); T_ = np.array(T_); c.SetCells(len(T_), numpy_to_vtkIdTypeArray(np.c_[np.full(len(T_), 3), T_].ravel().astype(np.int64), deep=1)); P.SetPolys(c)
    N = vtk.vtkPolyDataNormals(); N.SetInputData(P); N.SetFeatureAngle(25); N.SplittingOn(); N.Update(); return N.GetOutput()
def render(items, f, pos, focal, up=(0, 1, 0), size=(1600, 1100), scale=None, edges=True, bg=(1, 1, 1)):
    """items: (polydata, rgb, opacity, vtkMatrix or None)"""
    R = vtk.vtkRenderer(); R.SetBackground(*bg)
    for P, col, op, M in items:
        m = vtk.vtkPolyDataMapper(); m.SetInputData(P); m.ScalarVisibilityOff(); A = vtk.vtkActor(); A.SetMapper(m); A.GetProperty().SetColor(*col); A.GetProperty().SetOpacity(op); A.GetProperty().SetSpecular(.25); A.GetProperty().SetSpecularPower(30); A.GetProperty().SetAmbient(.22)
        if M is not None: A.SetUserMatrix(M)
        R.AddActor(A)
        if edges and P.GetNumberOfCells() > 200:
            e = vtk.vtkFeatureEdges(); e.SetInputData(P); e.BoundaryEdgesOff(); e.NonManifoldEdgesOff(); e.ManifoldEdgesOff(); e.FeatureEdgesOn(); e.SetFeatureAngle(25); c_ = vtk.vtkCleanPolyData(); c_.SetInputData(P); e.SetInputConnection(c_.GetOutputPort()); mm = vtk.vtkPolyDataMapper(); mm.SetInputConnection(e.GetOutputPort()); mm.ScalarVisibilityOff(); B = vtk.vtkActor(); B.SetMapper(mm); B.GetProperty().SetColor(.15, .15, .15); B.GetProperty().SetLineWidth(1.4); B.GetProperty().SetOpacity(op)
            if M is not None: B.SetUserMatrix(M)
            R.AddActor(B)
    w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetMultiSamples(8); w.SetSize(*size); w.AddRenderer(R); c = R.GetActiveCamera(); c.SetPosition(*pos); c.SetFocalPoint(*focal); c.SetViewUp(*up); R.SetUseDepthPeeling(1); w.SetAlphaBitPlanes(1)
    if scale: c.ParallelProjectionOn(); c.SetParallelScale(scale)
    R.ResetCameraClippingRange(); L = vtk.vtkLightKit(); L.AddLightsToRenderer(R); w.Render(); g = vtk.vtkWindowToImageFilter(); g.SetInput(w); g.ReadFrontBufferOff(); g.Update(); W = vtk.vtkPNGWriter(); W.SetFileName(f); W.SetInputConnection(g.GetOutputPort()); W.Write()
def mat(t):
    M = vtk.vtkMatrix4x4(); [M.SetElement(r, c, t.Value(r+1, c+1)) for r in range(3) for c in range(4)]; return M
