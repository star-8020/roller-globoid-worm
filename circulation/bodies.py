"""Optional CAD tessellation audit. A screen, never a continuous roller certificate."""
import numpy as np
from scipy.spatial import cKDTree
from .model import N, LOAD, dot, norm, unit


def mesh_check(tri, p, u, r, cutoff=.15,planes=None):
    """Per pose lower projection bounds against triangle surfaces at those poses.
    Small/negative results need contact classification or an exact B-rep check.
    No inference about containment from surface separation alone.
    """
    centers = tri.mean(1)
    radii = norm(tri-centers[:,None,:]).max(1)
    best = np.full(len(p),cutoff)
    tree = cKDTree(p)
    low,high = -1.,3.
    while low < radii.max():
        ids = np.flatnonzero((radii>low)&(radii<=high))
        low, high = high, high*2
        if not len(ids):
            continue
        hits = cKDTree(centers[ids]).sparse_distance_matrix(
            tree,low+r.bound+cutoff,output_type="coo_matrix")
        sel = hits.data <= radii[ids[hits.row]]+r.bound+cutoff
        ti,pi = ids[hits.row[sel]], hits.col[sel]
        for start in range(0,len(ti),50000):
            key = slice(start,start+50000)
            i = pi[key]
            a,b,c = (t-p[i] for t in tri[ti[key]].transpose(1,0,2))
            v = u[i]

            def project(n):
                if planes is not None:
                    directions.append(n)
                x,y,z = dot(a,n),dot(b,n),dot(c,n)
                return np.maximum(np.minimum(np.minimum(x,y),z),
                                  -np.maximum(np.maximum(x,y),z))-r.support(dot(n,v))

            def reduce_set(mask):
                directions[:] = [dir_[mask] for dir_ in directions]
                return (ar[mask] for ar in (a,b,c,v,i,g))

            directions = []

            g = np.maximum(project(v),project(unit(np.cross(b-a,c-a))))
            a,b,c,v,i,g = reduce_set(g<cutoff)
            for _ in range(3):
                n = unit(np.cross(v,b-a))
                g = np.maximum(g,project(n))
                n = unit(a-v*dot(a,v)[:,None])
                g = np.maximum(g,project(n))
                a,b,c = b,c,a
            a,b,c,v,i,g = reduce_set(g<cutoff)
            if not len(i):
                continue
            for _ in range(3):
                edge = b-a
                radial = unit(a-v*dot(a,v)[:,None])
                for z in (-r.half, r.chamfer-r.half, r.half-r.chamfer, r.half):
                    # At a rim contact, the common normal also annihilates the edge.
                    den = dot(edge,v)
                    t = (z-dot(a,v))/np.where(np.abs(den)>1e-12,den,1.)
                    w = a + t[:,None]*edge
                    n = w - v*dot(v,w)[:,None]
                    g = np.maximum(g,project(unit(n*den[:,None]-v*dot(edge,n)[:,None])))
                for sign in [-1,1]:
                    g = np.maximum(g,project(unit(radial+sign*v)))
                    # Normal to the edge at a possible cone contact.
                    along = dot(edge,v)
                    ortho = edge-v*along[:,None]
                    rat = np.clip(along/np.maximum(norm(ortho),1e-20),-1,1)
                    perp = np.cross(v,unit(ortho))
                    n = unit(v-rat[:,None]*unit(ortho)+
                             sign*np.sqrt(1-rat**2)[:,None]*perp)
                    g = np.maximum(g,project(n))
                a,b,c = b,c,a
            if planes is not None:
                select = g < cutoff
                if select.any():
                    ds = np.stack(directions)[:,select]
                    t = np.stack([a,b,c])[:,select]
                    proj = np.einsum('knj,lnj->kln',ds,t)
                    pos,neg = proj.min(1),-proj.max(1)
                    score = np.maximum(pos,neg)-r.support(dot(ds,v[select]))
                    ids_dir = (np.argmax(score,axis=0),np.arange(select.sum()))
                    normal = ds[ids_dir]*np.where(pos[ids_dir]>neg[ids_dir],-1,1)[:,None]
                    assert np.allclose(score[ids_dir],g[select])
                    planes.append(np.c_[i[select],normal,g[select]])
            np.minimum.at(best,i,g)
    return best


def rotate(p, c, s, i, j):
    q = p.copy()
    q[:,i] = c*p[:,i]-s*p[:,j]
    q[:,j] = s*p[:,i]+c*p[:,j]
    return q


def wheel_frame(p,u,angle):
    """Worm-local -> original STEP assembly with the wheel fixed.
    Worm axis X, wheel center (0,-200,0), wheel angle -angle/20.
    """
    c,s = np.cos(angle), np.sin(angle)
    a,b = np.cos(angle/20),np.sin(angle/20)
    off = np.array([0.,200.,0.])
    return (rotate(rotate(p,c,s,1,2)+off,a,b,0,1)-off,
            rotate(rotate(u,c,s,1,2),a,b,0,1))


def wheel_check(tri,p,u,r,steps):
    # 40 identical teeth: two worm revolutions move the wheel one tooth.
    # Cartesian product of sampled screw angles and sampled path positions.
    result = np.full(len(p),.15)
    angles = np.zeros(len(p))
    lim = np.max(norm(tri[...,:2]+np.array([0,200.])))+r.bound+.16
    zlim = abs(tri[...,2]).max()+r.bound+.16
    queries = []
    for ang in np.arange(steps)*4*np.pi/steps:
        q,v = wheel_frame(p,u,ang)
        ids = np.flatnonzero((norm(q[:,:2]+[0,200])<=lim)&(abs(q[:,2])<=zlim))
        if len(ids):
            queries.append(np.c_[ids,np.full(len(ids),ang),q[ids],v[ids]])
    if queries:
        queries = np.vstack(queries)
        for start in range(0,len(queries),1200):
            chunk = queries[start:start+1200]
            g = mesh_check(tri,chunk[:,2:5],chunk[:,5:],r)
            for row,value in zip(chunk,g):
                i = int(row[0])
                if value < result[i]:
                    result[i],angles[i] = value,row[1]
    return result,angles
