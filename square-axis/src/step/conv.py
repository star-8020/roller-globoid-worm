"""my layouts -> the older Form class (rotation matrices + interpolated tooth), as a second, separate count"""
import store
import pickle,sys,numpy as np; from verify2 import *; import gen
def q(fn,k,f=None):
    Q=store.load(fn); return Q[k] if f is None else Q[k][1]
def rr(fn,k): r=store.load(fn)[k]; return (r['v'],r['C'],'V',0)
OPT_={'L':lambda:rr('L1.pkl',5),'J':lambda:rr('c7.pkl',3),'K':lambda:rr('c7.pkl',1),'F36':lambda:q('tp.pkl',4,1),'G36':lambda:q('h3.pkl',3),'F':lambda:q('h1.pkl',2),'F4':lambda:q('h1.pkl',4),'G':lambda:q('i2.pkl',0),'G2':lambda:q('i2.pkl',1),'H':lambda:q('i1.pkl',1),'Z':lambda:q('h2.pkl',0),'E':lambda:(np.array([200,148,0,.1,16,20.1,19.9,27,27.]),(16,32,5.,14.4,-1,0.),'V',0)}
W=dict(L=62.,J=62.,K=62.,F36=62.,G36=62.,F=62.,F4=62.,G=62.,G2=62.,H=62.,Z=70.,E=54.)
class Form2(Form):
    def __init__(s,nm,dt=.25,L=None):
        v,c,ty,_=OPT_[nm](); a,r,z0,th0,b,dl,dh,s0,s1=v; i,z2,D,LL,sd,g=c; d=np.radians; P_,t,u,n=gen.frame(r,z0,d(th0),d(b),float(sd),a,np.cos(d(g)),np.sin(d(g)),float(i)); L=L or LL
        lo,hi=th0-dl,th0+dh; u=-u
        if gen.F(a,i,z2,r,z0,th0,b,sd,lo,hi,-s0,s1,D=D,L=LL,gdeg=g).run(4)[0,0]<0: P_=P_*[1,1,-1]; u=u*[-1,1,-1]; lo,hi=-hi,-lo      # same thing turned half round the centre line
        w=W[nm]; s.__dict__.update(ty=ty,a=a,r2=r,i=float(i),z2=z2,g=d(g),b=d(b),t0=d(th0),lo=d(lo),hi=d(hi),z0=P_[2],D=D,L=L,w=w,Rmax=160.,LR=19.7 if LL==16.8 else LL+1.4 if D!=4 or LL<20 else 23.8); s.lod,s.hid=lo,hi
        s.e=np.array([np.cos(s.g),0,np.sin(s.g)]); s.O=np.array([0,a,0.]); s.C,s.u=P_,u
        s.y=np.linspace(-L/2-2.5,L/2+2.5,13); s.q=np.linspace(s.lo,s.hi,int((hi-lo)*i/2.)+1); X=np.array([[Ro.from_rotvec(-s.e*(s.i*q)).as_matrix()@(Wh(q)@(s.C+y*s.u)-s.O) for y in s.y] for q in s.q]); s.W=X
        s.ts=np.linspace(s.lo,s.hi,int(round((hi-lo)/dt))+1); s.z=np.linspace(-w/2,w/2,57); s.F=[s._pos(t) for t in s.ts]; s.step=gen.F(a,i,z2,r,z0,th0,b,sd,th0-dl,th0+dh,-s0,s1,D=D,L=LL,gdeg=g).step
def chk(nm):
    f=Form2(nm); f.table(); f.rnd=np.random.default_rng(1).random(60); r=solve(f,nph=60); return nm,np.round(f.C,1),np.round(f.u,2),round(f.lod,1),round(f.hid,1),say(r)+' p5 %.0f'%np.percentile(r[:,0],5),'Fx %.0f Fy %.0f Fz %.0f kN'%tuple(r[:,4:7].mean(0)/1e3)
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as x:
        for o in x.map(chk,sys.argv[1:] or ['E','F','F4','G','G2','H','Z']): print(*o,flush=True)
