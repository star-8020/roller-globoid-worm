"""Prototype 320: torque if worm raceway and tooth flank come from the pure geared 20:1 motion (no relief)."""
import numpy as np
from flank import *
from results import DESIGNS, FLANKS
from flank import Loop
n="wheel 320"; d=DESIGNS[n]
L=Loop(d,(None,FLANKS[n]),False,60); print("optimised flank: min, mean torque, loaded rollers",np.round(L.cap(),1))
p,q,z,R,F=family(d); H=F.min(0); res=F-H
print("envelope: untouched strips of worm, max residual um",round(res.min(1).max()*1e3,2))
H0=F[len(q)//2]+np.tensordot(FLANKS[n],basis(z,R),1); w=-(F-H0).min(1); print("relief on worm in optimised design, range um",round(np.ptp(w)*1e3,1),"tooth flank optimised minus envelope um",np.round((H0-H).min()*1e3),np.round((H0-H).max()*1e3))
dref,Q0=d0q0(d);k=Q0/dref**(10/9)/NR;f=RI((q,z),res);ct=np.cos(p.pa)*np.cos(np.arctan(p.r2/(p.ratio*p.r1)))*p.r2/1e3
for err in(0,):
  T=[];N=[]
  for t,Q,zz,al in rollers(d,p,False,60):
    g=f(np.stack([Q,zz],-1)); l=k*np.clip(g.min()+dref-g,0,None)**(10/9);T.append(l.sum()*ct);N.append((l.sum(1)>.05*Q0).sum())
  print("pure motion: min, mean torque, loaded rollers",round(min(T)),round(np.mean(T)),round(np.mean(N),1))
