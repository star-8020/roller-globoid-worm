from t1 import *
def P(w,t0,lo=-15,hi=15,b=16,r=160.):
    c,_=generated(200,148,20,0.,d(b),d(t0),1,10.4,zmax=w/2*1.1); m=Mesh(c,200,148,20,40,0.,d(lo),d(hi),4,10.4,w,nz=57,nth=81,ns=81,Rmax=r); T,n,nt=m.bed(nph=60); print(w,t0,"T %.0f/%.0f rollers %.1f/%.1f"%(T.min(),T.mean(),n.min(),n.mean()))
for t0 in (-15,-14,-13,-12): P(54,t0)
P(80,-15); P(80,-15,r=170.)
