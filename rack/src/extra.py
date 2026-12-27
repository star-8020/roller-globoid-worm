"""Preload by thicker rollers in one row, lower pressure, and nominal tooth root stress."""
from screen import *
f=Form(); n=65; ax=np.cos(np.radians(f.beta))*np.cos(f.lam); Q2,d2=hertz(f.D,f.Leff,2000.); K=Q2/d2**(10/9)
print('roller thicker than zero backlash by, um | approach in each row, um | N per roller | MPa | preload along the axis, kN | contact stiffness of both rows, N/um')
for o in (2,4,6,8):
    # one row thicker by o: both rows are squeezed, each by o/2 (measured across the roller); equal rollers in number
    x=o*1e-3/2; q=K*x**(10/9); print(o,'|',o/2,'|',round(q),'|',round(2000*np.sqrt(q/Q2)),'|',round(n*q*ax/1e3,1),'|',round(2*n*K*10/9*x**(1/9)*ax**2/1e3))
for p in (800,1000,1200,1500,2000): print(p,'MPa: even sharing',round(n*Q2*(p/2000)**2*ax/1e3,1),'kN; with stretch',round(solve(f,.3,pmax=p)[0]/1e3,1),'kN')
s=pitch(f); q=Q2/s; t=f.t+2*(f.h+f.clear)*np.tan(np.radians(f.beta)); print('nominal bending at the tooth root at 2000 MPa',round(6*q*(f.h+f.clear)/t**2),'MPa')
print('worm track',round(151*s),'mm; rollers per circuit about',151+round(BODY/(f.D+.1))+2*10 if (BODY:=130) else 0)
