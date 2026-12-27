"""Return-guide fitting using local separating planes taken from the actual worm."""
from pathlib import Path
import numpy as np
from scipy.sparse import hstack,vstack,csr_matrix,eye,kron
from scipy.optimize import linprog
from .model import Path3D, Roller, TURNS, dot, norm, N

CACHE = Path(__file__).parent / "data" / "guide.npz"


def capture(rows, worm_triangles, wheel_triangles):
    from .bodies import mesh_check
    x = np.r_[np.arange(140,154.01,.0625),np.arange(170,184.,.0625)]
    for name,row in rows.items():
        out = []
        mesh_check(worm_triangles,*Path3D(row)(x),Roller(),.128,out)
        d = np.vstack(out)
        d[:,0] = x[d[:,0].astype(int)]
        yield name,np.vstack([d[compact(d)],exit_planes(row,worm_triangles,wheel_triangles)])


def exit_planes(data, worm, wheel):
    """Sample a complete 720 degree screw cycle around the outgoing edge."""
    from .bodies import mesh_check,wheel_frame,rotate
    x = np.arange(139.5,140.51,.03125)
    p,u = Path3D(data)(x)
    out = []
    mesh_check(worm,p,u,Roller(),.07,out)
    walls = np.vstack(out)
    walls[:,0] = x[walls[:,0].astype(int)]
    angles = np.arange(360)*np.pi/90
    xx = np.repeat(x,len(angles))
    ang = np.tile(angles,len(x))
    q,v = wheel_frame(np.repeat(p,len(angles),0),np.repeat(u,len(angles),0),ang)
    ids = np.flatnonzero((norm(q[:,:2]+[0,200])<166.5)&(abs(q[:,2])<34.5))
    out = []
    mesh_check(wheel,q[ids],v[ids],Roller(),.034,out)
    faces = np.vstack(out)
    ind = ids[faces[:,0].astype(int)]
    b = ang[ind]
    faces[:,0] = xx[ind]
    n = rotate(faces[:,1:4],np.cos(b/20),-np.sin(b/20),0,1)
    faces[:,1:4] = rotate(n,np.cos(b),-np.sin(b),1,2)
    return np.vstack([walls[compact(walls)],faces[compact(faces)]])


def compact(d):
    # Keep the tightest plane in every angular cell. Recheck ALL planes after
    # each fit before accepting the control points.
    keys = np.c_[d[:,0],np.round(d[:,1:4]*8)]
    ids = np.argsort(d[:,4])
    sub = np.unique(keys[ids],axis=0,return_index=True)[1]
    return ids[sub]


def controls():
    return np.r_[np.arange(139.75,140.25,.125),np.concatenate([np.arange(a+.25, b-.24, .125) for a,b in TURNS]), N-.1875, N-.125]


def basis(x):
    d = np.abs(x[:,None]-controls()[None,:])*8
    d[:, -2:] *= 2
    return np.where(d<1, (4-6*d*d+3*d**3)/6, np.maximum(2-d,0)**3/6)


def fit(data, path, planes, target=.018):
    """LP for translations. Axis corrections are fixed for each outer design.
    The support change for an orientation trial is evaluated exactly on each plane.
    """
    x, n, gap = planes[:,0],planes[:,1:4],planes[:,4]
    p,u = path(x)
    p0,u0 = Path3D(data)(x)
    r = Roller()
    before = gap+dot(p-p0,n)+r.support(dot(u0,n))-r.support(dot(u,n))
    # Fade to intentional contact before the start of the working race.
    # At the last half station, release the contact before the free return.
    # A negative floor is only allowed in the working contact transition.
    desired = np.clip(.0018 + .058*(x-140), -.016, target)*np.minimum(1.,((N-x)/.15)**2)
    rhs = desired-before
    q = len(controls())
    z = np.eye(q)
    D = np.diff(z,n=2,axis=0)
    I = eye(q*3)
    D = kron(csr_matrix(D),eye(3))
    P = vstack((I,D),format='csr')
    penalty = vstack((hstack((P,-eye(P.shape[0]))),hstack((-P,-eye(P.shape[0])))))
    cost = np.r_[np.zeros(3*q),np.ones(3*q),np.full(D.shape[0],4.)]
    ids = compact(planes)
    for _ in range(5):
        A = csr_matrix((basis(x[ids])[:,:,None]*n[ids,None,:]).reshape(len(ids),-1))
        G = hstack((-A,csr_matrix((A.shape[0],P.shape[0]))))
        res = linprog(cost, A_ub=vstack((G,penalty)), b_ub=np.r_[-rhs[ids],np.zeros(penalty.shape[0])],
                      bounds=[(-.085,.085)]*(q*3)+[(0,None)]*P.shape[0], method='highs')
        if not res.success:
            raise ValueError("return guide constraints infeasible")
        c = res.x[:3*q].reshape(q,3)
        xs,rev = np.unique(x,return_inverse=True)
        residual = dot((basis(xs)@c)[rev],n)-rhs
        active = np.flatnonzero(residual < -1e-6)
        if not len(active):
            return c
        ids = np.union1d(ids,active)
    raise ValueError("return guide fit did not converge")
