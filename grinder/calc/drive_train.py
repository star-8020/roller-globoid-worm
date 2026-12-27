"""Drive train numbers: spur pair 24:60 on the fast side, drum 37.5 and sector 300 with steel bands on the slow side."""
import numpy as np
rn=148*np.cos(np.radians(16))*np.cos(np.radians(8.1)); as_=np.pi/648000; print("normal shift per arcsec of slow axis %.3f um; per arcsec of fast axis %.4f um"%(rn*as_*1e3,rn*as_*1e3/20))
R,r,t=300,37.5,.1; i=2.5
def out(n,slow_rad): print("%-60s %.2f um at the flank"%(n,slow_rad*rn*1e3))
out("drum off centre by 2 um (amplitude)",.002/R); out("drum radius 1 um wrong, over 30 deg",np.radians(30)*.001/r); out("sector radius 5 um off, over 30 deg",np.radians(30)*.005/R)
out("band 1 um thicker along its length (neutral line 0.5), 30 deg",np.radians(30)*.0005/r); out("pinion 24 teeth m2.5, grade N5 limit +-9.5 um at r 30",.0095/30/20); out("gear 60 teeth, grade N5 limit +-12.5 um at r 75",.0125/75/8)
out("table bearing runout 2 um seen over +-15 deg only (x0.26)",.002*.26/148)
out("bought worm gear, lead error 30 um at pitch radius 120",.030/120); out("dead centre axial wobble 0.5 um",.0005/148/np.cos(np.radians(16)))
b=10; L=200; E=206e3; k=E*b*t/220; print("bands: bending %.0f MPa, twist edge %.0f MPa, each %.0f N/mm, two at the tooth %.1f N/um"%(E*t/(2*r),E*(b/2*np.pi/2/L)**2/2,k,2*k*(R/148)**2/1e3), "drum turn for 36 deg: %.0f deg"%(36*R/r))
print("micrometer at r=60 mm on the fast shaft per 1 um of infeed: %.1f um"%(1e-3/rn*20*60*1e3))
Lg=17; d=6; I=np.pi*d**4/64
for n,Em in(("carbide",600e3),("steel",206e3)): print(n,"6 mm shank, 17 mm free: %.0f N/um at the tip"%(3*Em*I/Lg**3/1e3))
d=4;I=np.pi*3**4/64; print("4 mm pin on 3 mm carbide shank: %.1f N/um"%(3*600e3*I/Lg**3/1e3))
# wear, G ratio assumed
G=300; lw=2*np.radians(30)*20/2*0+np.radians(600)*54; Aw=4*lw*12; Ag=80*12*57
for n,A,N in(("worm",Aw,4),("wheel",Ag,80)): print(n,"ground area %.0f mm2, 0.15 mm stock %.0f mm3; pin loses (G=300) %.1f um radius rough, %.2f um for the last 3 um"%(A,A*.15,A*.147/G/(np.pi*8*12)*1e3,A*.003/G/(np.pi*8*12)*1e3), "per flank %.3f"%(A*.003/G/(np.pi*8*12)*1e3/N))
rng=np.random.default_rng(0)
def ring(dv,n=2000):      # balls of slightly different size touching all round; second ring seats in the gaps and averages over 40
    d=20+rng.uniform(-dv,dv,(n,40)); g=(d+np.roll(d,-1,1))/2; p=np.cumsum(g,1); e=p-np.arange(1,41)*p[:,-1:]/40; return e-e.mean(1,keepdims=True)
for dv in(.00025,.0005): 
    a,b=ring(dv),ring(dv); err=np.array([[(a[k]-np.roll(b[k],s)).mean() for s in range(40)] for k in range(300)]); raw=a.std()*1e3; 
    # mean over balls is zero for perfect averaging; friction leaves a part. report the unaveraged one as the worst case
    print("40 balls +-%.2f um: single ball place sd %.2f um at the ball ring (r 127); averaged over 40 pairs much smaller"%(dv*1e3,raw))
