"""Voxel FEM (8-node bricks) of the worm end: how stiff and how stressed is the blunt-cut wall that backs the last rollers of raceway A?
usage fem.py q_deg h_mm   last loaded roller at wheel angle q, second one 4.5 mm further in, each 2270 N (2000 MPa over 10.4 mm)"""
import sys; sys.path.insert(0,'./work/s320')
from view import *; from path import *
import scipy.sparse as sp, time
from scipy.sparse.linalg import cg, LinearOperator
q0,h=float(sys.argv[1]),float(sys.argv[2]); F=2270.; t0=time.time(); solidf=sys.argv[3] if len(sys.argv)>3 else './work/out/worm.brep'
def line(q): 
    C,u=rowpt(np.radians(q),'A'); X,n,uu,t=row(np.array(np.radians(q)),np.array(0.)); return C,u,rx(n,-i*np.radians(q)+i*GAM)
qs=[q0,q0-np.degrees(4.5/57)/20]; L=[line(q) for q in qs]; f0=np.degrees(cyl(L[0][0])[2])
ce=L[0][0]; lo=np.array([ce[0]-13.,ce[1]-24,ce[2]-24]); hi=np.array([51.,ce[1]+24,ce[2]+24]); N=np.ceil((hi-lo)/h).astype(int)
P=poly(load(solidf),.03,.1)
im=vtk.vtkImageData(); im.SetSpacing(h,h,h); im.SetOrigin(*(lo+h/2)); im.SetDimensions(*N); im.AllocateScalars(vtk.VTK_UNSIGNED_CHAR,1); im.GetPointData().GetScalars().Fill(1)
cl=vtk.vtkCleanPolyData(); cl.SetInputData(P); st=vtk.vtkPolyDataToImageStencil(); st.SetInputConnection(cl.GetOutputPort()); st.SetOutputOrigin(*(lo+h/2)); st.SetOutputSpacing(h,h,h); st.SetOutputWholeExtent(im.GetExtent()); s2=vtk.vtkImageStencil(); s2.SetInputData(im); s2.SetStencilConnection(st.GetOutputPort()); s2.SetBackgroundValue(0); s2.Update()
from vtk.util.numpy_support import vtk_to_numpy
O_=vtk_to_numpy(s2.GetOutput().GetPointData().GetScalars()).reshape(N[::-1]).transpose(2,1,0)>0
from scipy.ndimage import label
lb,_=label(O_); k=lb[0][O_[0]]; O_&=lb==np.bincount(k).argmax()
E,nu=208e3,.3; g=1/np.sqrt(3); D=E/(1+nu)/(1-2*nu)*np.array([[1-nu,nu,nu,0,0,0],[nu,1-nu,nu,0,0,0],[nu,nu,1-nu,0,0,0],[0,0,0,.5-nu,0,0],[0,0,0,0,.5-nu,0],[0,0,0,0,0,.5-nu]])
nd=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]]); sg=2*nd-1
def Bm(p):
    d=np.array([[sg[a,j]*np.prod([(1+sg[a,m]*p[m]) for m in range(3) if m!=j])/8*2/h for j in range(3)] for a in range(8)]); B=np.zeros((6,24))
    for a in range(8): x,y,z=d[a]; B[:,3*a:3*a+3]=[[x,0,0],[0,y,0],[0,0,z],[y,x,0],[0,z,y],[z,0,x]]
    return B
Ke=sum(Bm((a,b,c)).T@D@Bm((a,b,c)) for a in (-g,g) for b in (-g,g) for c in (-g,g))*h**3/8
el=np.argwhere(O_); M=N+1; idx=lambda v:v[...,0]*M[1]*M[2]+v[...,1]*M[2]+v[...,2]; en=idx(el[:,None]+nd[None]); un,inv=np.unique(en,return_inverse=True); en=inv.reshape(en.shape); X=np.stack(np.unravel_index(un,M),-1)*h+lo
ed=(en[:,:,None]*3+np.arange(3)).reshape(len(en),24); K=sp.csr_matrix((np.tile(Ke.ravel(),len(en)),(np.repeat(ed,24,1).ravel(),np.tile(ed,(1,24)).ravel())))
f=np.zeros(3*len(X)); from scipy.spatial import cKDTree; T=cKDTree(X)
sn=np.unique(en[~O_[tuple(np.clip(el+[-1,0,0],0,None).T)]])                               # nodes of cells open towards -x: the raceway side
Ts=cKDTree(X[sn]); lines=[]
for C,u,n in L:
    pts=C+2*n+np.linspace(-5.2,5.2,41)[:,None]*u; _,j=Ts.query(pts); lines.append((sn[j],n)); 
    for k in j: f[3*sn[k]:3*sn[k]+3]+=F/41*n
fix=(X[:,0]<lo[0]+.01)|(np.hypot(X[:,1],X[:,2])<27.); fr=np.repeat(~fix,3); Kf=K[fr][:,fr]; d=1/Kf.diagonal(); u=np.zeros(len(f)); r,info=cg(Kf,f[fr],rtol=1e-6,maxiter=4000,M=LinearOperator(Kf.shape,lambda v:d*v)); u[fr]=r; U=u.reshape(-1,3)
S=(u[ed]@(D@Bm((0,0,0))).T); vm=np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*(S[:,3]**2+S[:,4]**2+S[:,5]**2)); cc=lo+(el+.5)*h; s1=np.linalg.eigvalsh(np.stack([np.stack([S[:,0],S[:,3],S[:,5]],-1),np.stack([S[:,3],S[:,1],S[:,4]],-1),np.stack([S[:,5],S[:,4],S[:,2]],-1)],1))[:,-1]
dm=np.full(len(cc),9.)
for C,uu,n in L: w=cc-(C+2*n); a_=np.clip(w@uu,-5.2,5.2); dm=np.minimum(dm,np.linalg.norm(w-a_[:,None]*uu,axis=1))
m=(dm>2.)&(cc[:,0]>lo[0]+3); k=np.where(m)[0][vm[m].argmax()]; k2=np.where(m)[0][s1[m].argmax()]; fm=lambda p:(round(p[0],1),round(float(np.hypot(p[1],p[2])),1),round(float(np.degrees(np.arctan2(-p[2],-p[1]))),1))
print(f'q {q0} h {h}: elements {len(el)} cg {info} {time.time()-t0:.0f}s; deflection along the contact normal um: last roller',(1e3*(U[lines[0][0]]@L[0][2])[[0,20,40]]).round(1),'second',(1e3*(U[lines[1][0]]@L[1][2])[[0,20,40]]).round(1),'| max von Mises',vm[k].round(0),fm(cc[k]),'max tension',s1[k2].round(0),fm(cc[k2]))
