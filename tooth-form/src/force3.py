import pickle; from force2 import *; import force as FF; from final import P
S0=open('force.py').read()
def run(name,r,k,v,m,present,pf,over):
    src=S0.replace("pre=.012/2",f"pre={over}/2").replace("rm/(1.03*m.D)",f"rm/({pf}*m.D)"); ns={'__name__':'x'}; exec(compile(src,'f','exec'),ns); ns['run']=lambda *a,**kw:r; ns['mk']=lambda *a:m; ns['Mesh']=lambda *a,**kw:m; ns['generated']=lambda *a,**kw:(None,0); print('=====',name,'narrowed by',over); ns['force'](k,v,name=name,present=present)
if __name__=="__main__":
    k0=(200,20,40,4,10.4,49.); v0=np.array([16,0.,.1,-15,15,148.,0.])
    import simple; simple.UB[6]=32
    vv=np.array([16,0.,0.1,-15,15,148.,0.]); m0=mk(vv,k0,True) if False else None
    u=vv.copy(); c,_=generated(200,148.,20,0.,d(16),d(.1),1,10.4,zmax=30); mm=Mesh(c,200,148.,20,40,0.,d(-15),d(15),4,10.4,49,nz=45,nth=61,ns=71); mm=withpins(mm,(0.,)); bad=mm.G>8; e=np.where(bad,-9,-mm.G).max(0); e=np.where(e<-8,0,e); mm.G=np.where(bad,9.,mm.G+e[None])
    st,r,o=pickle.load(open('fair_old.pkl','rb')); o_=discrete(mm,nph=60); print('main model, present:',o_[:,0].min(),o_[:,0].mean(),o_[:,1].mean())
    for ov in (.012,.006): run('present',r,k0,v0,mm,True,4.59/4,ov)
    st,r,o=pickle.load(open('fair_new.pkl','rb')); k=(200,20,40,4,10.4,60.); v=np.array([P['b'],d(P['gdeg']),P['t0'],P['lo'],P['hi'],P['r2'],P['z0']]); m=simp(v,k,True); m.G[:,m.z<-14]=9.; w=v.copy(); w[6]=0
    for ov in (.012,.006): run('new',r,k,w,m,False,4.43/4,ov)
    st,r,o=pickle.load(open('fair_three.pkl','rb')); k=(200,40/3,40,4,10.4,60.); v=np.array([7.43,d(4.992),43.17,23.6,42.68,146.52,16.2]); m=simp(v,k,True); m.G[:,m.z<-14]=9.; w=v.copy(); w[6]=0; run('3 starts',r,k,w,m,False,4.44/4,.012)
