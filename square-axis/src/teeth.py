"""Root bending of wheel teeth under the calculated roller forces (clamped plate, 8-node bricks with bubble-free bending correction via many layers)."""
import store
import numpy as np,pickle,sys,re; import gen; from cm2 import build
from cm2 import *
src=open('gen.py').read().split('if __na'+'me__')[0].replace('cache=True','cache=False')
src=src.replace("out=np.zeros((nph,6));","out=np.zeros((nph,6)); det=np.zeros((nph,900,7,7));")
src=src.replace("G[c,v]=(hh-(d*n).sum())*(N*n).sum()+e_;","det[p,c,v,0:3]=X; det[p,c,v,3:6]=N; G[c,v]=(hh-(d*n).sum())*(N*n).sum()+e_;")
src=src.replace("if anyv: tn[c]=k; c+=1","if anyv:\n                    tn[c]=k+100; det[p,c,:,6]=0.; c+=1")
src=src.replace("if e>0: qv=ks*e**(10/9); sm+=qv;","if e>0: qv=ks*e**(10/9); det[p,j,v,3:6]*=qv; det[p,j,v,6]=tn[j]; sm+=qv;")
src=src.replace("    return out\nclass F","    return det\nclass F")
ns={}; exec(compile(src,'g','exec'),ns)
def split(d):
    T=[]
    for p in range(len(d)):
        m=d[p,:,:,6]!=0; X=d[p][m][:,:3]; N=d[p][m][:,3:6]; k=d[p][m][:,6]
        for kk in np.unique(k): T.append((p,X[k==kk],N[k==kk]))
    return T
def forces(q,nph=60):
    v,c,ty,_=q; F0=opt.F; opt.F=ns['F']; f=build(v,c); d=f.run(nph,seed=2); opt.F=F0; return f,split(d),build_o(q,nph)
def build_o(q,nph):
    v,c,ty,_=q; f=build(v,c); return f.run(nph,seed=2)
def ref(nph=60):
    from verify2 import pinline
    d=np.radians; C,u=pinline(200.,147.5,20.,d(3.4),d(8.),d(36.),16.); G=ns['F']; res=[]
    for cl in (ns['F'],gen.F):
        f=cl(200.,20.,40,147.5,16.,33.5,0.,1,24,43,-46,14,D=4.,L=10.4,gdeg=3.4,LR=11.8); g2=ns if cl is ns['F'] else gen.__dict__
        f.P=np.array(C,float); f.u=-np.array(u,float); t=g2['vel'](f.P,d(33.5),200.,f.cg,f.sg,20.); t/=np.linalg.norm(t); f.u-=t*(t@f.u); f.u/=np.linalg.norm(f.u); f.t=t; n=np.cross(t,f.u); f.n=n*np.sign(n[0]); zs=sorted([(-30-C[2])/t[2],(30-C[2])/t[2]])
        f.th,f.S,f.w,f.h=g2['field'](f.P,f.t,f.u,f.n,200.,f.cg,f.sg,20.,f.lo,f.hi,zs[0],zs[1],7.7,39,31,7); f.H=g2['envel'](f.h,39,31,7); res.append(f.run(nph,seed=2))
    d,o=res; T=[]
    for p in range(nph):
        m=d[p,:,:,6]!=0; X=d[p][m][:,:3]; N=d[p][m][:,3:6]; k=d[p][m][:,6]
        for kk in np.unique(k): T.append((p,X[k==kk],N[k==kk]))
    return f,T,o
E_=(np.array([200,148,0,.1,16,20.1,19.9,27,27.]),(16,32,5.,14.4,-1,0.),'V',0)
L=lambda fn,k: store.load(fn)[k]
CASES=dict(F=lambda:forces(L('h1.pkl',2)),G=lambda:forces(L('i2.pkl',0)),H=lambda:forces(L('i1.pkl',1)),F36=lambda:forces(L('tp.pkl',4)[1]),G36=lambda:forces(L('h3.pkl',3)),E=lambda:forces(E_),ref=ref)
ROOT=dict(F=138.5,G=134.7,H=150.2,F36=151.4-9.5,G36=148.5-13.5,E=138.5,ref=140.)
if __name__=="__main__":
    for nm in sys.argv[1:]:
        f,T,o=CASES[nm](); print(nm,say(f,o) if 0 else 'T %.0f p5 %.0f loaded %.1f min %.0f rpm %.0f'%(np.abs(o[:,0]).mean(),np.percentile(np.abs(o[:,0]),5),o[:,1].mean(),o[:,1].min(),f.rpm)); pickle.dump((ROOT[nm],T,np.abs(o[:,0]),o[:,4],f.r),open(store.OUT+'/tf_%s.pkl'%nm,'wb'))
