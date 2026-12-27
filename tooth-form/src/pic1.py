from pic import *
st,r,o=pickle.load(open('fair_old.pkl','rb')); st2,r2,o2=pickle.load(open('fair_new.pkl','rb'))
def pick(r,o,n,T): 
    s=[(abs(x[0]-T)+(0 if x[1]==n else 1e4),i) for i,x in enumerate(r)]; return min(s)[1]
k=pick(r,o,5,r[:,0].mean()); k2=pick(r2,o2,13,r2[:,0].mean()); print('present',r[k,:4],'new',r2[k2,:4]); I=np.eye(3)
X,U,q,x=rollers(o,k,I); X2,U2,q2,x2=rollers(o2,k2,M); print(len(X),(q>.05).sum(),len(X2),(q2>.05).sum())
W,W2=cache('pwheel',.08),cache('wheel',.08); w,w2=cache('pworm',.05),cache('worm',.05)
# present: tooth centre 2.17 deg ahead of the roller row's own frame
from asm import wheel_tr as wt
import asm
def wtr0(th): c,s=np.cos(th),np.sin(th); T=gp_Trsf(); T.SetValues(*[float(v) for v in (c,s,0,0,-s,c,0,-200,0,0,1,0)]); return T
g0=np.radians(2.17); gn=np.radians(1.8412)
TW=mat(wtr0(x+g0)); TW2=mat(wt(x2+gn)); Tw=mat(turn(AXW,20*(x+g0))); Tw2=mat(turn(AXW,20*(x2+gn)))
bl=(.72,.82,.95); gr=(.80,.84,.88)
R=[(cyl(a,b),colour(c),1,None) for a,b,c in zip(X,U,q)]; R2=[(cyl(a,b),colour(c),1,None) for a,b,c in zip(X2,U2,q2)]
cam=dict(up=(0,0,1),size=(1500,1000)); 
render([(W,bl,1,TW)]+R,'out/a1.png',(0,420,130),(0,-55,0),scale=62,**cam); render([(W2,bl,1,TW2)]+R2,'out/a2.png',(35,420,130),(35,-60,0),scale=62,**cam)
v=dict(up=(0,1,0),size=(1500,1100)); render([(W,bl,1,TW),(w,gr,1,Tw)]+R,'out/b1.png',(230,150,420),(0,-120,0),scale=190,**v); render([(W2,bl,1,TW2),(w2,gr,1,Tw2)]+R2,'out/b2.png',(230,150,420),(0,-120,0),scale=190,**v)
