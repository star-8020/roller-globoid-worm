"""Optional Open CASCADE I/O for the published RGW320 assembly."""
import hashlib
import tempfile
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Ax1, gp_Pnt, gp_Dir, gp_Trsf, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader,STEPControl_Writer,STEPControl_AsIs
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS,TopoDS_Iterator,TopoDS_Compound

from .model import NAMES, N, norm, unit, read_rows, DATA
from .guide import capture, compact
from .solve import digest

ORIGINAL = "6e5937198e1fd600464869ede0d0f9eaab873c1c02a92b7e165a9a718ae55762"


def explore(s,kind=TopAbs_SOLID):
    it = TopExp_Explorer(s,kind)
    while it.More():
        yield it.Current()
        it.Next()


def sub(s):
    it = TopoDS_Iterator(s)
    while it.More():
        yield it.Value()
        it.Next()


def load_step(file):
    r = STEPControl_Reader()
    if r.ReadFile(str(file))!=IFSelect_RetDone or not r.TransferRoots():
        raise ValueError(f"cannot load {file}")
    return r.OneShape()


def pose(solid):
    for f in explore(solid,TopAbs_FACE):
        a = BRepAdaptor_Surface(TopoDS.Face_s(f))
        if a.GetType()==GeomAbs_Cylinder:
            cy = a.Cylinder()
            v = np.array(cy.Axis().Direction().Coord())
            p = np.array(cy.Location().Coord())+v*(a.FirstVParameter()+a.LastVParameter())/2
            if abs(cy.Radius()-2)>1e-6 or abs(a.LastVParameter()-a.FirstVParameter()-11.4)>1e-6:
                raise ValueError("unexpected roller")
            return np.r_[p,v]
    raise ValueError("no cylinder")


def assembly(file):
    file = Path(file)
    if file.suffix.lower()=='.zip':
        with ZipFile(file) as z:
            src = z.read('assembly-320_pure-motion.step')
    else:
        src = file.read_bytes()
    if hashlib.sha256(src).hexdigest()!=ORIGINAL:
        raise ValueError("reference STEP differs, revalidate station order and guide cache")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)/'assembly.step'
        p.write_bytes(src)
        parts = list(sub(load_step(p)))
    if len(parts)!=11:
        raise ValueError("unexpected assembly structure")
    for key,a in read_rows().items():
        b = np.array([pose(t) for t in explore(parts[2+NAMES.index(key)])])
        if b.shape!=a.shape or np.max(np.abs(a-b))>1e-7:
            raise ValueError(f"{key} station order mismatch")
    return parts


def mesh(shape,tol):
    job = BRepMesh_IncrementalMesh(shape,tol,False,.14,True)
    if not job.IsDone():
        raise ValueError("mesh failed")
    out = []
    for f in explore(shape,TopAbs_FACE):
        loc = TopLoc_Location()
        t = BRep_Tool.Triangulation_s(TopoDS.Face_s(f),loc)
        tr = loc.Transformation()
        vs = np.array([t.Node(i+1).Transformed(tr).Coord() for i in range(t.NbNodes())])
        faces = np.array([t.Triangle(i+1).Get() for i in range(t.NbTriangles())])
        out.append(vs[faces-1])
    return np.vstack(out)


def prepare(parts,output):
    cached = {k:d for k,d in capture(read_rows(),mesh(parts[0],.006),mesh(parts[1],.006))}
    np.savez_compressed(output,source=digest(DATA),**cached)


def placement(template):
    coords = pose(template)
    p0,v0 = coords[:3],coords[3:]
    def place(p,v):
        axis = np.cross(v0,v)
        angle = np.arctan2(norm(axis),v0@v)
        if norm(axis)<1e-10:
            axis = np.cross(v0,np.eye(3)[np.argmin(abs(v0))])
        rot,trans = gp_Trsf(),gp_Trsf()
        rot.SetRotation(gp_Ax1(gp_Pnt(*p0),gp_Dir(*axis)),angle)
        trans.SetTranslation(gp_Vec(*(p-p0)))
        return template.Moved(TopLoc_Location(trans.Multiplied(rot)))
    return place


def intersection(a,b):
    job = BRepAlgoAPI_Common(a,b)
    if not job.IsDone():
        raise ValueError("B-rep common failed")
    mass = 0.
    for s in explore(job.Shape()):
        g = GProp_GProps()
        BRepGProp.VolumeProperties_s(s,g,1.e-7)
        mass += abs(g.Mass())
    return mass


def export(parts,items,folder,phase=0.,full=False):
    place = placement(next(explore(parts[2])))
    shapes,expected = [],[]
    builder = BRep_Builder()
    for k,m in items.items():
        group = TopoDS_Compound()
        builder.MakeCompound(group)
        p,v = m(phase+np.arange(m.count))
        expected.append(np.c_[p,v])
        for x,u in zip(p,v):
            builder.Add(group,place(x,u))
        shapes.append(group)
    writer = STEPControl_Writer()
    if full:
        shapes = parts[:2]+shapes+parts[6:]
    for s in shapes:
        if writer.Transfer(s,STEPControl_AsIs)!=IFSelect_RetDone:
            raise ValueError("STEP transfer failed")
    path = Path(folder)/('RGW320_assembly.step' if full else 'RGW320_rollers.step')
    if writer.Write(str(path))!=IFSelect_RetDone:
        raise ValueError("STEP write failed")
    readback = list(sub(load_step(path)))
    groups = readback[2:6] if full else readback
    if len(groups)!=4:
        raise ValueError("missing STEP group")
    for a,b in zip(expected,groups):
        poses = np.asarray([pose(s) for s in explore(b)])
        if (not BRepCheck_Analyzer(b).IsValid() or poses.shape!=a.shape
                or np.max(abs(a-poses))>1e-6):
            raise ValueError("STEP readback mismatch")
    print(f"Validated {sum(len(a) for a in expected)} roller poses: {path}")
