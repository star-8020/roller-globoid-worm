import store
import sys; from ex import *; os.makedirs(store.OUT+'/deliv',exist_ok=True); from stepdoc import *; import pyvista as pv
OUT=store.OUT+"/deliv/"
COL=dict(worm=(.80,.84,.88),wheel=(.72,.82,.95),A=(.95,.45,.19),B=(.15,.49,.88),shaft=(.62,.66,.70),ring=(.80,.84,.88),ring2=(.88,.86,.74))
def place(X,U): t=gp_Trsf(); t.SetTransformation(gp_Ax3(gp_Pnt(*map(float,X)),gp_Dir(*map(float,U))),gp_Ax3(gp_Pnt(0,0,0),gp_Dir(0,0,1))); return t
def roller():
    r=P.get('D',4.)/2; LH=dict(J=4.9,K=6.9,L=6.9).get(N,7.9 if r>2.2 else 5.9); return revolve([(0,0,-LH),(r-.2,0,-LH),(r,0,-LH+.2),(r,0,LH-.2),(r-.2,0,LH),(0,0,LH)],AZ)
def mesh(s,tol=.12):
    from OCP.BRepMesh import BRepMesh_IncrementalMesh; from OCP.StlAPI import StlAPI_Writer; BRepMesh_IncrementalMesh(s,tol,False,.25,True); fn=f'/tmp/m{os.getpid()}.stl'; w=StlAPI_Writer(); w.ASCIIMode=False; w.Write(s,fn); m=pv.read(fn); return m
def T4(t): return np.array([[t.Value(r,c) for c in range(1,5)] for r in range(1,4)]+[[0,0,0,1]])
def go(parts,stem,title,AB):
    """parts: [(shape,label,colour key,trsf or None)] """
    A,B=AB; d_=Doc('a'); X=d_.asm(title); 
    for s,n,c,t in parts: d_.put(X,d_.part(s,n,COL[c]),n,t)
    ro=roller()
    for S_,n in ((A,'A'),(B,'B')):
        l=d_.part(ro,'roller '+n,COL[n]); [d_.put(X,l,f'{n}{k}',place(p,u)) for k,(p,u) in enumerate(S_)]
    d_.write(OUT+stem+'.step'); report(OUT+stem+'.step'); pics(parts,AB,stem)
def pics(parts,AB,stem,ex=0.):
    pv.OFF_SCREEN=True; rm=mesh(roller(),.03); MS=[(mesh(s).transform(T4(t),inplace=False) if t is not None else mesh(s),COL[c]) for s,n,c,t in parts]
    for S_,n in zip(AB,'AB'): MS.append((pv.merge([rm.transform(T4(place(p,u)),inplace=False) for p,u in S_]),COL[n]))
    pickle.dump([(m.points,m.faces,c) for m,c in MS],open(store.OUT+f'/{stem}_m.pkl','wb')); shot(stem)
def shot(stem,out=None,pos=(260,130,420),foc=(0,-30,0),scale=160,size=(1500,1050)):
    pl=pv.Plotter(off_screen=True,window_size=size); pl.set_background('white')
    for p,f,c in pickle.load(open(store.OUT+f'/{stem}_m.pkl','rb')): pl.add_mesh(pv.PolyData(p,f).compute_normals(split_vertices=True,feature_angle=30),color=c,smooth_shading=True,specular=.25)
    pl.enable_parallel_projection(); pl.camera_position=[pos,foc,(0,1,0)]; pl.camera.parallel_scale=scale; pl.enable_anti_aliasing('ssaa'); pl.screenshot(out or store.OUT+f'/{stem}.png'); pl.close()
if __name__=="__main__":
    r=getrows(); print('step',r[2:],len(r[0])); go([(load(OD+'worm.brep'),'worm','worm',None),(load(OD+'wheel.brep'),'wheel sector','wheel',wt(0.))],sys.argv[1],sys.argv[2],r[:2])
