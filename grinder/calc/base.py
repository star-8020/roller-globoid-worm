"""Model of the 320 mm prototype; run directly to see which strip of the worm shapes the tooth."""
import numpy as np,sys
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','draft','src')); sys.dont_write_bytecode=True
from flank import *
from results import DESIGNS
d=DESIGNS["wheel 320"]; p,q,z,R,F=family(d,121)
if __name__=='__main__':
    print(np.degrees(p.pa),p.r1,p.r2,p.ratio,z[-1])
    am=F.argmin(0); print("q index of the envelope (0..120):\n",am[::10])
    print("F at R=0, z rows, q=-15,-7.5,0,7.5,15 (um)"); 
    for iz in range(0,61,10): print(round(z[iz],1),np.round(1e3*F[[0,30,60,90,120],iz,2]))
    E=(F[120]-F.min(0))*1e3; print("single end strip minus full envelope: max um",E.max().round(2)); print("where z",z[np.unravel_index(E.argmax(),E.shape)[0]])
    print(np.round(E[::5,:].max(1),2))
    from geometry import frame
    for Q in(-15,0,15):
        P0,t,u,n=frame(p,np.radians(Q)); print(Q,"P0",P0.round(2),"u",u.round(4),"tilt in xy from y",round(float(np.degrees(np.arctan2(u[0],u[1]))),2),"n",n.round(3),"t",t.round(3))
    