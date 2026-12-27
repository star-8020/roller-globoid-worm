from force import *; import force as F, verify2 as V; from simple2 import *; import simple; simple.UB[6]=32
from final import P
class Dummy: pass
def go(name,r,k,v,m,present=False,over=.012):
    F.run=lambda *a,**kw: r; F.mk=lambda *a: m; F.Mesh=lambda *a,**kw: m; F.generated=lambda *a,**kw:(None,0)
    s=open('force.py').read(); print('=====',name,V.say(r)); return F.force(k,v,name=name,present=present)
if __name__=="__main__":
    from verify import run
    k,v=PRES; r=run(200,148,20,40,0.,16,-12,-15,15,4,10.4,54,quiet=True); m=Mesh(generated(200,148,20,0.,d(16),d(-12),1,10.4,zmax=30)[0],200,148,20,40,0.,d(-15),d(15),4,10.4,54,nz=45,nth=61,ns=71); go('present',r,k,v,m,True)
    f=V.Form(**{**P,'dt':.15}); f.table(); r=V.solve(f,nph=24); k=(200,20,40,4,10.4,64); v=np.array([8,d(3.4),36,24,43,147.5,0.]); vv=v.copy(); vv[6]=16; go('new 20:1',r,k,v,simp(vv,k,True))
    k=(200,40/3,40,4,10.4,56.); R=pickle.load(open('simple2B.pkl','rb')); v3=R[0][1]; print('3-start params',v3); f=V.Form(a=200.,r2=v3[5],i=40/3,z2=40,gdeg=np.degrees(v3[1]),b=v3[0],t0=v3[2],lo=v3[3],hi=v3[4],z0=v3[6],w=56.,dt=.15); f.table(); r=V.solve(f,nph=24); w3=v3.copy(); w3[6]=0; go('new 13.3:1',r,k,w3,simp(v3,k,True))
