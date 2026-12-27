"""Worm shaft supports for the 320 mm prototype: axial + tilting stiffness, drag, back-driving, heat, life.
Units N, mm, N/um where noted. CAT = catalogue value, ASM = assumed, CALC = calculated here. Change F0/geometry at the top to rescale."""
import numpy as np
from scipy.optimize import brentq
E=206e3; r2,r1,i,pa=148.,52.,20.,np.radians(16); SPAN=165.; h=r2/i               # h = lever (mm) of the worm axial force about the worm axis
Kc,Kt=118.,288.                                                       # N m/arcsec at the wheel, contacts and teeth (table-sizing model, 12 um narrower groove)
F_MESH=2222.; LM=.4                                                   # mesh preload per row (N), rolling+sliding lever in the mesh (mm, ASM)
HOUS=5000.; COR=.58                                                   # N/um: housing seat (ASM); COR = catalogue/calculated stiffness, from ZARN4580
um=1e3
def roller(F,Z,L,al):                                                 # one row, roller/raceway both sides (Palmgren), al = angle of load to the radial plane; returns N/um tangent
    Q=F/(Z*np.sin(al)); d=7.68e-5*Q**.9/L**.8/np.sin(al); return F/(.9*d)/um
def liftoff(F0): return F0*2**(1/.9)                                   # equal rows, line contact
def series(*k): return 1/sum(1/x for x in k)
def shaft(d,L): return E*np.pi*d*d/4/L/um
def Icirc(d): return np.pi*d**4/64
def tilt(ks,span,Kphi=0.,d=45.,arm=40.):                              # N/um at r1: radial springs ks (N/um) at both ends + moment springs Kphi (N mm/rad), series shaft ends of length arm
    a,b=ks; K=span**2*um*a*b/(a+b)+Kphi; Kb=1.5*E*Icirc(d)*span**2/arm**3; return series(K,Kb)/r1**2/um
# ---- calibration
al90=np.pi/2; z=roller(15112,22,6,al90)*2; print(f"ZARN4580 calculated {z:.0f} N/um against 3000 in the catalogue -> factor {3000/z:.2f}")
def trb(F,Z,L,al): ka=roller(F,Z,L,al)*COR; return ka,ka/(2*np.tan(al)**2)
al=np.arctan(.83/1.5)
for n,D,d,C0,Dw in (("31308",90,40,81.5e3,10.8),("31309",100,45,102e3,12.)):   # Z, Lwe backed out of C0 (ISO 76), Dw ASM
    dm=(D+d)/2; Z=int(np.pi*dm/(1.15*Dw)); L=C0/(44*(1-Dw*np.cos(al)/dm)*Z*Dw*np.cos(al)); print(n,"Z",Z,"Lwe %.1f"%L,"ka(4 kN) %.0f N/um each (corrected)"%trb(4000,Z,L,al)[0],"cone apex distance r/tan(al) %.0f"%(dm/2/np.tan(al)))
Z8,L8=16,None
dm=65.; Z8=int(np.pi*dm/(1.15*10.8)); L8=81.5e3/(44*(1-10.8*np.cos(al)/dm)*Z8*10.8*np.cos(al))
kn=.58*1500                                                           # needle bearing radial N/um, zero clearance (ASM)
def trbpair(F0,typ,span=164.):
    ka,kr=trb(F0,Z8,L8,al); side=series(ka,shaft(40,40),HOUS); eff=span+(1 if typ=="O" else -1)*dm*np.tan(al)
    return 2*side,tilt((series(kr,HOUS),)*2,eff,d=40.)
SK=.048*dm**.82*2*.72                                                 # SKF Gsl/Fa for 313 series, mm
opts={}
def one_end(k,ck,d=45.,x=90.): return series(k,shaft(d,x-46),HOUS),tilt((kn,kn),x+75,ck*1e6,d=d,arm=(x-46+29)/2)   # x = middle of the fixed bearing from the worm throat; needle bearing at 75; mean arm of both shaft ends
# name: (axial N/um, tilt N/um, drag low N m, drag high N m, added load lever mm (friction growing with load), F0, note)
def plain(D,mu): return mu*(2/3*((D/2)**3-22.5**3)/((D/2)**2-22.5**2))
seat=lambda A,p: 1/(2*.0005*um/ (2*np.sqrt(p))/A)/1 if 0 else 2*np.sqrt(p)*A/(.5)   # flat contact, delta(um)=0.5*sqrt(p[kgf/cm2]) (ASM)
def flange(D):
    A=np.pi/4*(D**2-45**2); p=5169/A*10.2; return A/10.2*2*np.sqrt(p)/.5
for D in (98.,63.):
    kf=flange(D); opts[f"flange bushing {D:.0f}"]=(series(kf,shaft(45,40),HOUS),tilt((1500,1500),170.),0,0,(plain(D,.05),plain(D,.1)),(.05,.1),0)
for F0 in (3000.,5000.):
    for t in "OX":
        a,b=trbpair(F0,t); opts[f"31308 pair {t}, {F0/1e3:.0f} kN"]=(a,b,2*.0004*2*.72*F0*dm/1e3,2*SK*F0*.15/1e3,(0,0),(0,0),F0)
ka=roller(5000,22,6,al90)*COR; opts["NKXR45 both ends, 5 kN"]=(2*series(ka,shaft(45,40),HOUS),tilt((kn,kn),150.,2*ka*um*27.5**2/2),1.2*10/30.2,3*1.2*10/30.2,(0,0),(0,0),5000.)
opts["45TAB07 DF/M ball pair"]=(*one_end(1270,700,45,77),.30,.30,(0,0),(0,0),4120.)
opts["ZKLN5090-2Z / BSN5090"]=(*one_end(1250,1000,50,85),.33,.45,(0,0),(0,0),4120.)
opts["ZKLN5090-2AP / BSN5090-DT"]=(*one_end(2200,2250,50,102),.66,1.35,(0,0),(0,0),8240.)
opts["ZARN4580, catalogue preload"]=(*one_end(3000,1340),1.2,3.6,(0,0),(0,0),15112.)
opts["ZARN4580, half preload"]=(*one_end(3000*.5**.1,1340*.5**.1),.6,1.8,(0,0),(0,0),7556.)   # drag taken proportional to preload; starting = 3x running, ASM
def radial(T):                                                         # radial bearing loads (N): separating + mesh preload, tilting, tangential
    F=T*1e3/r2; s=(F+0)*np.tan(pa)+2*F_MESH*np.sin(pa); m=F*r1/SPAN; t=F*h/r1; return [np.hypot(s/2+q*m,t/2) for q in (1,-1)]
def back(T,o,hi,mesh=True):
    ax,ti,lo,h_,lev,mur,F0=o; F=T*1e3/r2; loss=(h_ if hi else lo)+F*lev[hi]/1e3+sum(radial(T))*((mur[hi]*22.5) if mur[hi] else .003*24)/1e3
    if mesh: loss+=LM*(F+2*F_MESH)/1e3
    return 1-loss/(F*h/1e3)
def defl(k,F=2000e6/400/1e3):                                          # um at 400 mm for 5 kN (2000 N m)
    ks=k*um*r2**2/1e3*np.pi/648000; K=series(Kc*.96,Kt,ks); return 2000/K*np.pi/648000*.4e6
rows=[]
print(f"\nT 765 N m: axial {765e3/r2:.0f} N, ideal worm torque {765/i:.1f} N m, radial loads {[round(x) for x in radial(765.)]} N; mesh preload drag {LM*2*F_MESH/1e3:.1f} N m (ASM)")
print("support stiffness N/um: axial, tilt at r1, both | deflection um | back-driving % at 100, 300, 765 N m (best..worst) | wheel torque to start N m")
for n,o in opts.items():
    k=series(o[0],o[1]); st=[]
    for hi in (0,1):
        f=lambda T: back(T,o,hi); st.append(brentq(f,.01,5e4) if f(5e4)>0 else np.inf)
    e=[f"{100*back(T,o,0):.0f}..{100*back(T,o,1):.0f}" for T in (100.,300.,765.)]; rows.append((n,o,k,st))
    print(f"{n:32s} {o[0]:5.0f} {o[1]:6.0f} {k:5.0f} | {defl(k):4.0f} | {'  '.join(e)} | {st[0]:.0f}..{st[1]:.0f}")
print("\nreference: deflection at 1500 N/um %.0f, 700 N/um %.0f"%(defl(1500),defl(700)))
print("\nheat, shaft 10 K warmer than housing")
for n,F0 in (("O",3000.),("O",5000.),("X",3000.),("X",5000.)):
    ax=trbpair(F0,n)[0]; Leff=164+(-1 if n=="O" else 1)*2*(dm/2)/np.tan(al); print("31308",n,F0,"free growth %.1f um, preload change %+.1f kN"%(Leff*11.7e-3*10,(-1 if n=='O' else 1)*Leff*11.7e-3*10*ax/4/1e3))
o=opts["NKXR45 both ends, 5 kN"]; print("NKXR45 both ends: growth %.1f um, preload +%.1f kN"%(150*.117,150*.117*o[0]/4/1e3)); print("one-end types: shaft slides %.0f um in the needle bearing, preload unchanged"%(165*.117))
print("\nlife L10 h at 660 rpm, 765 N m all the time")
F=5169.; H=lambda C,P,p: (C/P)**p*1e6/60/660
for n,C,P,p in (("ZARN4580",61e3,15112+F/2,10/3),("ZARN half",61e3,7556+F/2,10/3),("ZKLN-2AP",83e3,8240+F/2,3),("ZKLN5090",51e3,4120+F/2,3),("45TAB07",59.5e3,4120+F/2,3),("31308 5 kN",91.1e3,.4*radial(765.)[0]+.72*(5000+F/2),10/3),("NKXR45 5 kN",59e3,5000+F/2,10/3)): print(f"{n:12s} P {P:6.0f} N  {H(C,P,p):9.0f} h")
print("\nplain flange at 765 N m, 660 rpm: pressure, speed, pv, power at mu 0.05 and 0.1")
for D in (98.,63.):
    A=np.pi/4*(D*D-45**2); v=np.pi*(D+45)/2*660/6e4; print(D,"%.1f MPa %.1f m/s pv %.1f, %.0f / %.0f W"%(F/A,v,F/A*v,F*v*.05,F*v*.1))
print("lift-off axial load kN: 31308 3/5 kN %.1f/%.1f, ZARN %.1f"%tuple(liftoff(x)/1e3 for x in(3000,5000,15112)))

print("\nlimits of the choice, ZARN4580")
o=opts["ZARN4580, half preload"]
for x in (.5,.6,.7): print("worst back-driving %.0f %% reached at %.0f N m wheel (320)"%(100*x,brentq(lambda T: back(T,o,1)-x,20,5000)))
for r in (148.,210.): print("r2 %.0f: 15 kN axial = %.0f N m"%(r,15*r))
for F in (5169.,10e3,15e3,20e3): print("F %.0f N: life %.0f h (half), %.0f h (full preload), lift-off margin half %.1f"%(F,H(61e3,7556+F/2,10/3),H(61e3,15112+F/2,10/3),liftoff(7556)/F))
COR=1.; a,b=trbpair(3000.,"O"); k=series(a,b); print("31308 O 3 kN without the 0.58 correction: %.0f N/um, %.0f um"%(k,defl(k)))
COR=.58
for q in (2500,5000,1e4): HOUS=q; a=one_end(2800,1250); k=series(*a); print("housing %.0f N/um -> ZARN half %.0f N/um, %.0f um"%(q,k,defl(k)))
