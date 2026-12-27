"""Large-roller / carburized tapered roller bearings against 31308 and ZARN4580. Same method and 0.58 correction as support.py.
Dw is ASM (0.43 x section height), Z = full pitch / 1.15 Dw, Lwe backed out of C0 (ISO 76). O arrangement, one bearing each side of the worm."""
import io,contextlib,numpy as np
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()): import support as s
s.HOUS=5000.; s.COR=.58
def geo(d,D,C0,e,sec=None):
    al=np.arctan(e/1.5); dm=(d+D)/2; Dw=.43*(sec or (D-d)/2); Z=int(np.pi*dm/(1.15*Dw)); L=C0/(44*(1-Dw*np.cos(al)/dm)*Z*Dw*np.cos(al)); return al,dm,Dw,Z,L
WH=dict(half=160.,a=200.,body=46.)
def x0(D,wall=7.,gap=1.5):
    half,a,m=WH['half'],WH['a'],WH['body']+14
    return max(m,np.sqrt((half+gap)**2-(a-D/2-wall)**2)) if a-D/2-wall<half+gap else m   # first x where a full ring of housing clears the wheel
#      name              d      D      T      C0     C(ISO/JIS)  e    Y   sec
B={"31308 (SKF)":      (40.,  90.,  25.25, 81.5e3, 91.1e3, .83,.72,None),
   "31309 class 5 NSK": (45., 100.,  27.25, 109e3, 118e3, .83,.73,None),
   "JW4549/JW4510":    (45.,  95.,  29.,   114e3, 118e3, .87,.69,None),
   "55200C/55437 NTN": (50.8,111.125,30.16,157e3, 115e3, .88,.68,None),
   "72225C/72487 NTN": (57.15,123.825,36.51,217e3,171e3, .74,.81,36.5),
   "78215C/78551 NTN": (53.975,140.03,36.51,245e3,191e3, .87,.69,None)}
def pair(b,F0,x=None):
    d,D,T,C0,C,e,Y,sec=b; al,dm,Dw,Z,L=geo(d,D,C0,e,sec); xi=(x or x0(D))+6; xc=xi+T/2; ka,kr=s.trb(F0,Z,L,al); arm=xc-WH['body']
    ax=2*s.series(ka,s.shaft(d,arm),s.HOUS); span=2*xc; ti=s.tilt((s.series(kr,s.HOUS),)*2,span+dm*np.tan(al),d=d,arm=arm)
    lo=2*.0004*2*Y*F0*dm/1e3; hi=2*.048*np.sin(al)/np.sin(np.arctan(.83/1.5))*dm**.82*2*Y*F0*.15/1e3
    dT=(span-dm/np.tan(al))*11.7e-3*10*ax/4/1e3
    return dict(al=np.degrees(al),dm=dm,Dw=Dw,Z=Z,L=L,x=xi,span=span,ka=ka,ax=ax,ti=ti,k=s.series(ax,ti),lo=lo,hi=hi,dT=-dT,C0=C0,C=C,Y=Y)
def table(F0,T,r2=148.,i=20.,Tl=None):
    s.r2,s.h=r2,r2/i; F=T*1e3/r2; wh=r2>150
    print(f"\n=== preload {F0/1e3:.1f} kN, wheel {T:.0f} N m, r2 {r2:.0f}, axial {F/1e3:.1f} kN, lift-off {s.liftoff(F0)/1e3:.1f} kN")
    print("name | angle Dw* Z* Lwe* | starts at x, span | ka each, support total N/um, defl um | drag N m | back-driving % at %s | start N m | preload +10 K kN | S0 normal, 3x shock | L10 h"%Tl)
    for n,b in B.items():
        q=pair(b,F0); o=(q["ax"],q["ti"],q["lo"],q["hi"],(0,0),(0,0),F0); f=[f"{100*s.back(t,o,0):.0f}..{100*s.back(t,o,1):.0f}" for t in Tl]
        st=[brentq(lambda t: s.back(t,o,h),.01,5e4) for h in (0,1)]; Fr=s.radial(T)[0]
        S=[q["C0"]/max(.5*Fr+.4*x,Fr) for x in (F0+F/2,max(3*F,F0+1.5*F))]; P=.4*Fr+q["Y"]*(F0+F/2)
        print(f"{n:18s} | {q['al']:.0f} {q['Dw']:.1f} {q['Z']} {q['L']:.1f} | {q['x']:.0f} {q['span']:.0f} | {q['ka']:.0f} {q['k']:.0f} {s.defl(q['k']):.0f} | {q['lo']:.2f}..{q['hi']:.1f} | {' '.join(f)} | {st[0]:.0f}..{st[1]:.0f} | {q['dT']:+.1f} | {S[0]:.0f}, {S[1]:.0f} | {(q['C']/P)**(10/3)*1e6/60/660:.0f}")
    for n,k,ck,p,md,C,C0,d,xc in (("ZARN4580 half",3000*.5**.1,1340*.5**.1,7556.,.6,61e3,177e3,45.,90.),("ZARN4580 full",3000,1340,15112.,1.2,61e3,177e3,45.,90.),("ZARF45130 heavy",4000,2100,33549.,3.5,154e3,405e3,45.,101.)):
        xc+=WH['body']-46; off=2*WH['body']-17; a=s.series(k,s.shaft(d,xc-WH['body']),s.HOUS); t=s.tilt((s.kn,s.kn),xc+off,ck*1e6,d=d,arm=(xc-WH['body']+29)/2); o=(a,t,md,3*md,(0,0),(0,0),p); kk=s.series(a,t); st=[brentq(lambda x: s.back(x,o,h),.01,5e4) for h in (0,1)]
        P=p+F/2 if F<s.liftoff(p) else F
        print(f"{n:18s} | support {kk:.0f} N/um, defl {s.defl(kk):.0f} | drag {md:.1f}..{3*md:.1f} | {' '.join(f'{100*s.back(t_,o,0):.0f}..{100*s.back(t_,o,1):.0f}' for t_ in Tl)} | start {st[0]:.0f}..{st[1]:.0f} | S0 {C0/P:.0f}, {C0/max(3*F,p+1.5*F):.0f} | {(C/P)**(10/3)*1e6/60/660:.0f} h | lift-off {s.liftoff(p)/1e3:.0f} kN")
table(3000.,765.,Tl=(300.,765.)); table(5000.,765.,Tl=(300.,765.))
print("\nO 420 wheel (a 300, r1 90, body length 140 ASM). The deflection column still uses the 320 mesh stiffness: compare support stiffness only")
WH.update(half=219.,a=300.,body=70.); s.r1,s.SPAN=90.,230.; table(7500.,3150.,r2=210.,Tl=(1000.,3150.)); table(10000.,3150.,r2=210.,Tl=(1000.,3150.))
WH.update(half=160.,a=200.,body=46.); s.r1,s.SPAN=52.,165.; s.r2,s.h=148.,7.4
print("\nsame envelope and C0, only the roller size changed (31309, 3 kN): Dw, Z, Lwe -> stiffness of one bearing")
for Dw in (8.,10.,12.,14.):
    al=np.arctan(.83/1.5); dm=72.5; Z=int(np.pi*dm/(1.15*Dw)); L=16.; C0=44*(1-Dw*np.cos(al)/dm)*Z*L*Dw*np.cos(al); print(f"Dw {Dw:.0f} Z {Z} Lwe 16: C0 {C0/1e3:.0f} kN, ka {s.trb(3000.,Z,L,al)[0]:.0f} N/um")
print("\none end matched pair (2 x JW4549 or 31309 DF) + NK45/20, preload 3 kN")
for n in ("JW4549/JW4510","31309 class 5 NSK"):
    q=pair(B[n],3000.); a,t=s.one_end(2*q["ka"],2*q["ka"]*1e3*(q["dm"]/2)**2/2*2/1e6,45.,x0(B[n][1])+6+B[n][2]); print(n,"support %.0f N/um, defl %.0f"%(s.series(a,t),s.defl(s.series(a,t))))
print("without the 0.58 correction, 3 kN:"); s.COR=1.
for n in B: k=pair(B[n],3000.)["k"]; print(n,"%.0f N/um %.0f um"%(k,s.defl(k)))
s.COR=.58
b=lambda Q,L,R: np.sqrt(4*Q/L*R/(np.pi*113e3))
print("\nstandstill: contact half-width um at 3 kN preload, and the roller movement for a table wobble of 5 arcsec")
for n in ("31308 (SKF)","78215C/78551 NTN"):
    q=pair(B[n],3000.); Q=3000/q["Z"]/np.sin(np.radians(q["al"])); print(n,"b %.0f um, movement +-%.0f um"%(1e3*b(Q,q["L"],q["Dw"]/2*.85),5*20/206265*q["dm"]/2/2*1e3))
