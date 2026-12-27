# present form (flank facing throat, both sides of throat): what do width, wrap, worm radius, tooth count give?
import numpy as np
from t1 import *
print('--- standard form, wider/more wrap')
def best(a,i,z,b,wr,D,L,w):
    o=None
    for t0 in (-wr,-wr+2,-wr+4):
        c,_=generated(a,148,i,0.,d(b),d(t0),1,L,zmax=w/2*1.1); m=Mesh(c,a,148,i,z,0.,d(-wr),d(wr),D,L,w); T,n,nt=m.bed()
        if o is None or T.min()>o[0]: o=(T.min(),T.mean(),n.min(),n.mean(),nt.mean())
    print(f"a{a} i{i} z{z} flank{b} wrap±{wr} {D}x{L} w{w}: T {o[0]:.0f}/{o[1]:.0f} rollers {o[2]:.1f}/{o[3]:.1f} teeth {o[4]:.1f}",flush=True)
for w in (30,40,54,70,80): best(200,20,40,16,15,4,10.4,w)
for wr in (20,25,30): best(200,20,40,16,wr,4,10.4,54)
for wr in (30,): best(200,20,40,16,wr,4,10.4,80)
for a in (180,220,240): best(a,20,40,16,15,4,10.4,54)
for z,D,L in ((60,3,7.4),(80,2.5,5),(30,5,14.4)): best(200,20,z,16,15,D,L,54)
for i in (10,40): best(200,i,40,16,15,4,10.4,54)
for b in (30,45,60): best(200,20,40,b,15,4,10.4,54)
