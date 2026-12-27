"""B-rep tools on OCCT: tensor spline faces from point grids, closed tubes, sewing."""
import numpy as np
from scipy.interpolate import make_interp_spline
from OCP.gp import *
from OCP.Geom import Geom_BSplineSurface, Geom_BSplineCurve
from OCP.TColgp import TColgp_Array2OfPnt, TColgp_Array1OfPnt
from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
from OCP.BRepBuilderAPI import *
from OCP.BRepFill import BRepFill
from OCP.TopExp import TopExp_Explorer, TopExp
from OCP.TopAbs import *
from OCP.TopoDS import TopoDS, TopoDS_Shape, TopoDS_Compound
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Common, BRepAlgoAPI_Fuse
from OCP.TopTools import TopTools_ListOfShape
from OCP.BRepPrimAPI import *
def kn(t, k):                                             # full knot vector -> distinct knots, multiplicities
    u, m = [t[0]], [1]
    for x in t[1:]:
        if x - u[-1] < 1e-12: m[-1] += 1
        else: u.append(x); m.append(1)
    return u, m
UNI = False; PUQ = None; KEY = None
def surf_face(G, ku=3, kv=3, tol=1e-6):
    """interpolating tensor spline through the grid G[nu, nv, 3]"""
    nu, nv, _ = G.shape; pu = np.r_[0, np.cumsum(np.linalg.norm(np.diff(G, axis=0), axis=2).mean(1))]; pv = np.r_[0, np.cumsum(np.linalg.norm(np.diff(G, axis=1), axis=2).mean(0))]
    if UNI: pu, pv = np.arange(nu)*1., np.arange(nv)*1.
    if PUQ is not None and nu <= len(PUQ): j=[k for k in range(len(PUQ)-nu+1) if abs(KEY(G,k,nu))<1e-9] if KEY else [0]; pu = np.asarray(PUQ[j[0]:j[0]+nu],float) if j else np.arange(nu)*1.; pv=np.arange(nv)*1.
    ku, kv = min(ku, nu-1), min(kv, nv-1); a = make_interp_spline(pu, G, k=ku, axis=0); b = make_interp_spline(pv, a.c.transpose(1, 0, 2), k=kv, axis=0); c = b.c.transpose(1, 0, 2)
    P = TColgp_Array2OfPnt(1, nu, 1, nv)
    for r in range(nu):
        for s in range(nv): P.SetValue(r+1, s+1, gp_Pnt(*map(float, c[r, s])))
    def arr(t, k):
        u, m = kn(t, k); A, M = TColStd_Array1OfReal(1, len(u)), TColStd_Array1OfInteger(1, len(u)); [A.SetValue(q+1, float(x)) for q, x in enumerate(u)]; [M.SetValue(q+1, x) for q, x in enumerate(m)]; return A, M
    (U, MU), (V, MV) = arr(a.t, ku), arr(b.t, kv); S = Geom_BSplineSurface(P, U, V, MU, MV, ku, kv)
    return BRepBuilderAPI_MakeFace(S, tol).Face()
def shapes(s, kind):
    e, out = TopExp_Explorer(s, kind), []
    while e.More(): out.append(e.Current()); e.Next()
    return out
def sew(faces, tol=1e-4):
    w = BRepBuilderAPI_Sewing(tol); [w.Add(f) for f in faces]; w.Perform(); sh = shapes(w.SewedShape(), TopAbs_SHELL)
    assert len(sh) == 1 and w.NbFreeEdges() == 0, (len(sh), w.NbFreeEdges())
    m = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(sh[0])).Solid(); from OCP.BRepLib import BRepLib; BRepLib.OrientClosedSolid_s(m); return m
def seg(a_, b_, n): return a_[None] + np.linspace(0, 1, n)[:, None]*(b_-a_)[None]
def tube(walls, cuts=None):
    """walls: 4 grids [n, m, 3], consecutive walls sharing their long edges (last column = first column of the next);
    cuts: index of the sections at which the faces are divided. Closed by flat or ruled ends."""
    n = walls[0].shape[0]; cuts = [0] + list(cuts or []) + [n-1]; F = []
    for w in walls:
        for p0, p1 in zip(cuts[:-1], cuts[1:]): F.append(surf_face(w[p0:p1+1]))
    for e in (0, n-1):                                    # Coons patch over the end
        A, B, C, E = (w[e] for w in walls); m, k = len(A), len(B); u, v = np.linspace(0, 1, m)[:, None, None], np.linspace(0, 1, k)[None, :, None]; C, E = C[::-1], E[::-1]
        pa = np.r_[0, np.cumsum(np.linalg.norm(np.diff(A, axis=0), axis=1))]; pc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C, axis=0), axis=1))]
        G = (1-v)*A[:, None] + v*C[:, None] + (1-u)*E[None] + u*B[None] - ((1-u)*(1-v)*A[0] + u*(1-v)*A[-1] + (1-u)*v*C[0] + u*v*C[-1]); F.append(surf_face(G))
    return sew(F)
def props(s): g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g, 1e-7); return g.Mass()
def valid(s): return BRepCheck_Analyzer(s).IsValid()
def boole(op, A, B, fuzzy=0., par=True):
    o = op(); la, lb = TopTools_ListOfShape(), TopTools_ListOfShape(); [la.Append(x) for x in (A if isinstance(A, list) else [A])]; [lb.Append(x) for x in (B if isinstance(B, list) else [B])]
    o.SetArguments(la); o.SetTools(lb); o.SetRunParallel(par)
    if fuzzy: o.SetFuzzyValue(fuzzy)
    o.Build(); assert o.IsDone(); return o.Shape()
def solids(s): return [TopoDS.Solid_s(x) for x in shapes(s, TopAbs_SOLID)]
def revolve(wire_pts, ax, arcs={}):
    """wire_pts: list of 3-D points; arcs: {index: mid point} for the segment index -> index+1"""
    from OCP.GC import GC_MakeArcOfCircle
    W = BRepBuilderAPI_MakeWire(); n = len(wire_pts); P = [gp_Pnt(*map(float, q)) for q in wire_pts]
    for k in range(n):
        a_, b_ = P[k], P[(k+1) % n]; W.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(a_, gp_Pnt(*map(float, arcs[k])), b_).Value()).Edge() if k in arcs else BRepBuilderAPI_MakeEdge(a_, b_).Edge())
    return TopoDS.Solid_s(shapes(BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(W.Wire()).Face(), ax).Shape(), TopAbs_SOLID)[0])
def moved(s, tr): return BRepBuilderAPI_Transform(s, tr, True).Shape()
def turn(ax, ang): t = gp_Trsf(); t.SetRotation(ax, float(ang)); return t
def save(s, f): from OCP.BRepTools import BRepTools; BRepTools.Write_s(s, f)
def load(f): from OCP.BRepTools import BRepTools; s = TopoDS_Shape(); BRepTools.Read_s(s, f, BRep_Builder()); return s
