"""The whole grinder as triangle meshes in five moving groups. World: slow axis = z at the origin, fast axis = x at y 200.
groups: base (still), table (turns with the slow axis), top (upper index plate and what stands on it), fast, drum."""
import sys,os,pickle,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(H,"..","..",".."); sys.path.insert(0,os.path.join(ROOT,"grinder","first-test","calc")); sys.dont_write_bytecode=True
from parts import *
CACHE="/tmp/w/machine.pkl"; DEL=np.degrees((3.51+2.1)/148)*0+2.17      # roller row A stands 2.17 deg ahead of the tooth centre
S16,C16=np.sin(np.radians(16)),np.cos(np.radians(16)); LAM=np.arctan(148/(20*52.))
def frame(q):
    """pitch point, pin axis (away from the wheel centre), normal towards the worm thread; q in degrees from the foot of the common normal"""
    t=np.radians(q); s,c=np.sin(t),np.cos(t); P=np.array([148*s,148*c,0]); v=np.array([-148*c,148*s,-20*(200-148*c)]); v/=np.linalg.norm(v); er=np.array([s,c,0]); m=np.cross(v,er); m/=np.linalg.norm(m); e=np.cross(m,v); u=C16*e-S16*m; n=np.cross(u,v); return P,u,n*np.sign(-n[0])*1.
PLACES=((15.,0.),(9.75,75.),(3.75,-45.))       # place of the pin (deg) and direction of its hole in the bar (deg): chosen so that the gear phase stays the same
def rot(ax,a,o=(0,0,0)):
    a=np.radians(a); c,s=np.cos(a),np.sin(a); M=np.eye(4); i,j=[(1,2),(2,0),(0,1)][ax]; M[i,i]=c;M[i,j]=-s;M[j,i]=s;M[j,j]=c; o=np.array(o,float); M[:3,3]=o-M[:3,:3]@o; return M
O=(0,200,0); OD=(0,200,-AG)
def pose(psi,step=0.,lift=0.):
    """psi: table angle in degrees (towards +x); step: upper plate turned on the balls"""
    T=rot(2,-psi); L=np.eye(4); L[2,3]=lift; return dict(base=np.eye(4),table=T,top=T@L@rot(2,-step),fast=rot(0,20*psi,O),drum=rot(0,-20*psi*24/70,OD))
def build():
    import cadquery as cq
    src=open(os.path.join(ROOT,"grinder","first-test","calc","parts.py")).read(); src=src[:src.index("    slow=[k for k in P")]; g={"__name__":"__main__"}
    import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src,"parts","exec"),g)
    P=g["P"]; cyl,cx=g["cyl"],g["cx"]; M={}
    def mesh(w,tol=.08,ang=.12):
        V,F,k=[],[],0
        for s in(w.vals() if hasattr(w,"vals") else [w]):
            v,f=s.tessellate(tol,ang); v=np.array([x.toTuple() for x in v]); V.append(v); F.append(np.array(f)+k); k+=len(v)
        return np.concatenate(V),np.concatenate(F)
    def rod(p,u,l0,l1,r0,r1=None):
        p,u=np.array(p,float),np.array(u,float); u/=np.linalg.norm(u); a=cq.Vector(*(p+u*l0)); d=cq.Vector(*u)
        return cq.Workplane(obj=cq.Solid.makeCylinder(r0,l1-l0,a,d) if r1 is None else cq.Solid.makeCone(r0,r1,l1-l0,a,d))
    add=lambda grp,name,w,**k:M.__setitem__(name,(grp,*mesh(w,**k)))
    for k in P:
        if k in("12_test_shaft","13_index_bar","G1_gear24","G2_gear70") or k.startswith("10_centre_fast"): continue
        grp="table" if k[:2] in("03","04","05","06","07") or "inner" in k or k=="B2_balls_lower" else "top" if k in("08_upper_plate","B2_balls_upper") else "drum" if k=="11_drum_shaft" else "base"
        add(grp,k,P[k],**(dict(tol=.4,ang=.35) if "balls" in k else {}))
    def gear(z,x0,x1,yz,ph,bore):
        m=2.5; pr=[]; 
        for i in range(z):
            for d,r in((-.30,m*z/2-3.1),(-.24,m*z/2-1.2),(-.115,m*z/2+2.4),(.115,m*z/2+2.4),(.24,m*z/2-1.2),(.30,m*z/2-3.1)): a=2*np.pi*(i+d*1.02+ph)/z; pr.append((r*np.sin(a),r*np.cos(a)))
        return cq.Workplane("YZ",origin=(x0,A,yz)).polyline(pr).close().extrude(x1-x0).cut(cx(bore,x0-1,x1+1,yz))
    add("fast","G1_gear24",gear(24,XG-12.5,XG+12.5,0,.5,11).union(cx(20,XG-24.5,XG-12.5,0)).cut(cx(11,XG-25,XG+13,0))); add("drum","G2_gear70",gear(70,XG-12.5,XG+12.5,-AG,.0,20).union(cx(42.5,XG-24.5,XG-12.5,-AG)).cut(cx(20,XG-25,XG+13,-AG)))
    # ends that carry the worm or the bar: a stub with a clamp sleeve on the left, a long centre pin on the right
    add("base","C1_centre_L",P["10_centre_fast_L"]); pin=cq.Workplane("XZ",origin=(0,A,0)).polyline([(122,0),(139.3,10),(330,10),(330,0)]).close().revolve(360,(0,0,0),(1,0,0)); add("base","C2_centre_R",pin)
    add("fast","C3_sleeve",cx(11,XS0,-112,0).union(cx(32,-106,-78,0)).cut(cx(22.5,-112,-77,0)))
    arm=cq.Workplane("XY",origin=(-98,A,50)).box(12,16,44); mic=cq.Workplane("XZ",origin=(-98,A+8,62)).circle(5).extrude(-34).union(cq.Workplane("XZ",origin=(-98,A+30,62)).circle(8).extrude(-20)); peg=cq.Workplane("XY",origin=(-111.8,A-14,44)).box(8.4,8,58).union(cq.Workplane("XY",origin=(-102,A-14,66)).box(28,8,14)).union(cx(26,-117.4,-116,0).cut(cx(11,-118,-115,0))); back=lambda w:w.rotate((0,A,0),(1,A,0),-90); add("fast","I1_infeed",back(arm.union(mic))); add("fast","I2_peg",back(peg))
    # wheel on the table
    Wm,Wh=[cq.importers.importStep(os.path.join(ROOT,"step-320",n+"-320_pure-motion.step")).val() for n in("worm","wheel")]
    v,f=mesh(Wm,.03,.1); M["worm"]=("fast",v+[0,200,0],f); v,f=mesh(Wh,.04,.1); M["wheel"]=("top",v,f); ri=np.hypot(v[:,0],v[:,1]).min(); print("wheel inner radius",ri)
    add("top","T1_wheel_seat",cyl(140,ZF,-28).cut(cyl(ri+3,ZF,-28))); add("top","T2_wheel_clamp",cyl(133,28,36).cut(cyl(96,28,36)).union(cq.Workplane("XY",origin=(0,0,36)).polarArray(108,22.5,360,4).circle(7).extrude(8)))
    # spindle for the worm: stands on the upper plate, slides along its own axis
    def spindle(P0,u,s,name,grp,l=185.):
        """u: from the pin tip back to the motor; s = +1"""
        add(grp,name+"_pin",rod(P0,u,-5.7,6.3,4)); add(grp,name+"_shank",rod(P0,u,6.3,14,3)); add(grp,name+"_nose",rod(P0,u,13,21,8,12.5)); add(grp,name+"_body",rod(P0,u,21,21+l,12.5)); add(grp,name+"_cable",rod(P0,u,21+l,21+l+16,6))
    P0,u,n=frame(DEL); n=n*np.sign(np.dot(n,[-1,0,0])); Pw=P0+2*n; spindle(Pw,-u,1,"SW","top")            # tip towards the worm; pin (r 4) stands 2 mm further from the worm thread than the roller (r 2)
    a=np.degrees(np.arctan2(u[0],u[1])); c=Pw-u*95; hold=cq.Workplane("XY",origin=(0,0,ZF)).box(56,120,14,centered=(True,True,False)); rail=cq.Workplane("XY",origin=(0,0,ZF+14)).box(44,112,16,centered=(True,True,False))
    for y in(-38,38): rail=rail.union(cq.Workplane("XY",origin=(0,y,ZF+30)).box(44,24,38,centered=(True,True,False)))
    put=lambda w:w.rotate((0,0,0),(0,0,1),-a).translate((c[0],c[1],0)); body=rod(Pw,-u,20,220,12.55); add("top","H1_slide_base",put(hold)); add("top","H2_slide",put(rail).cut(body))
    # the rocking bar with three crossing holes
    bar=cx(22.5,-112,126,0).union(cx(31,-52,82,0)); holes=[]
    for q,b in PLACES:
        P1,u1,n1=frame(q); n1=n1*np.sign(np.dot(n1,[-1,0,0])); C=P1-2*n1; h=rod(C,u1,20,120,12.55).rotate((0,200,0),(1,200,0),-b); bar=bar.cut(h); holes.append((C,u1))
    add("fast","R1_bar",bar); C,u1=holes[0]; spindle(C,u1,1,"SR","fast")
    # cord, pulley, weight
    add("base","W1_pulley",cq.Workplane("YZ",origin=(141,-227,Z_BASE+100)).circle(13).extrude(8).union(cq.Workplane("XY",origin=(155,-222,Z_BASE)).box(12,16,118,centered=(True,True,False)))); add("base","W2_weight",cyl(52,-420,-300,(145,-240)))
    pickle.dump((M,holes,Pw,u),open(CACHE,"wb")); return M,holes,Pw,u
def band(psi):
    """steel band for table angle psi: on the sector rim, twisted across, round the drum"""
    xb=R+.6; lo,hi=[],[]; e=np.array([0,0,WB/2])
    for f in np.radians(np.linspace(-26-psi,0,24)): p=np.array([xb*np.cos(f),xb*np.sin(f),ZBAND]); lo.append(p-e); hi.append(p+e)
    for t in np.linspace(0,1,24)[1:]: a=t*np.pi/2; p=np.array([R,A*t,ZBAND]); d=np.array([np.sin(a),0,np.cos(a)])*WB/2; lo.append(p-d); hi.append(p+d)
    for w in np.radians(np.linspace(0,180-psi*R/RD,40))[1:]: p=np.array([R,A+(RD+.5)*np.sin(w),-AG-(RD+.5)*np.cos(w)]); d=np.array([WB/2,0,0]); lo.append(p-d); hi.append(p+d)
    V=np.array(lo+hi); k=len(lo); F=[[i,i+1,k+i+1] for i in range(k-1)]+[[i,k+i+1,k+i] for i in range(k-1)]; return V,np.array(F)
def pose_wheel(alpha,k,tooth=0,lift=0.,extra=0.):
    """hole k in use, bar standing alpha degrees from level, wheel set on tooth number `tooth`"""
    q,b=PLACES[k]; return pose((alpha+b)/20,q-b/20-DEL+9*tooth+extra,lift)
def spindle_tf(k,holes):
    """moves the spindle meshes made for hole 0 into hole k (bar frame)"""
    def fr(C,u): a=np.cross(u,[1,0,0]); a/=np.linalg.norm(a); m=np.eye(4); m[:3,:3]=np.stack([np.cross(a,u),a,u],1); m[:3,3]=C; return m
    return rot(0,-PLACES[k][1],O)@fr(*holes[k])@np.linalg.inv(fr(*holes[0]))
def load(): return pickle.load(open(CACHE,"rb")) if os.path.exists(CACHE) else build()
if __name__=="__main__": M,h,_,_=build(); print({k:len(v[2]) for k,v in M.items()})
