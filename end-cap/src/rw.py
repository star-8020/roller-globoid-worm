"""rollers in the two turns and at the raceway ends against the wheel, every mesh position (worm 0-360 deg, wheel turning 1/20)"""
from circ import *; from env import wheel_clear, skin, rx, i
L=Loop(sys.argv[1],.1); w={}
for a in range(0,360,6):
    C,u,t,g=L.rollers((a/7.3)%1); k=(t==1)|(t==3); X=skin(C[k],u[k],na=24,ny=9); 
    for st in (0,180):
        c=wheel_clear(rx(X,np.radians(a+st)),np.radians(a/20+(st/20 if st else 0))).reshape(k.sum(),-1).min(1)
        for cc,s_,tt in zip(c,g[k],t[k]):
            e=np.cumsum([np.diff(L.s)[L.tag==q].sum() for q in range(4)]); d=s_-e[0] if tt==1 else e[3]-s_; key=(int(tt),min(int(d//6)*6,36)); w[key]=min(w.get(key,9),float(cc))
print(sys.argv[1],{f'turn {k[0]} {k[1]}+ mm':round(v,3) for k,v in sorted(w.items())})
