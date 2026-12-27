"""Smallest gaps between things that move against each other, over the whole travel. Pin against the ground flank is meant to touch."""
from machine import *
import trimesh, fcl
WORM=("SR","R1","wheel","T1","T2"); WHEEL=("SW","H1","H2","worm")
def Pw_u(k):
    M,holes,Pw,u=load(); return u if k.startswith("SW") else holes[0][1]
def objs(skip): 
    M,*_=load(); out={}
    for k,(g,v,f) in M.items():
        if k.endswith("_pin"): c0=v.mean(0); ax_=np.linalg.svd(v-c0,full_matrices=False)[2][0] if 0 else (Pw_u(k)); w=(v-c0)-np.outer((v-c0)@ax_,ax_); v=v-w*(.06/4)
        if k.startswith(skip) or "balls" in k or k.startswith(("W2",)): continue
        b=fcl.BVHModel(); b.beginModel(len(v),len(f)); b.addSubModel(v,f); b.endModel(); out[k]=("spin" if k.startswith("SR") else g,b)
    return out
def run(skip,poses,watch):
    O_=objs(skip); best={}
    for lab,ps in poses:
        tf={g:fcl.Transform(m[:3,:3],m[:3,3]) for g,m in ps.items()}; C={k:fcl.CollisionObject(b,tf[g]) for k,(g,b) in O_.items()}
        for a in C:
            if not a.startswith(watch): continue
            for b in C:
                if O_[a][0]==O_[b][0] or {O_[a][0],O_[b][0]}=={"spin","fast"} or (b.startswith(watch) and b<a) : continue
                r=fcl.DistanceResult(); d=fcl.distance(C[a],C[b],fcl.DistanceRequest(),r); 
                if d<best.get((a,b),(1e9,))[0]: best[(a,b)]=(d,lab)
    return sorted((round(d,2),a,b,l) for (a,b),(d,l) in best.items() if d<12)
if __name__=="__main__":
    print("grinding the worm: table from -17 to +13 deg (pin over the whole raceway), 1.5 deg steps")
    for x in run(WORM,[("%.1f"%p,{**pose(p),"spin":np.eye(4)}) for p in np.arange(-15-DEL,15-DEL+.01,1.5)],("SW","H1","H2","worm","C3","I1","I2","G1","04","03")): print("  ",x)
    M,holes,Pw,u=load()
    for k in range(3):
        print("grinding the wheel: hole %d, bar rocking -41..+41 deg"%(k+1)); t=spindle_tf(k,holes); ps=[]
        for al in np.arange(-41,41.1,2): p=pose_wheel(al,k); ps.append(("%.0f"%al,{**p,"spin":p["fast"]@t}))
        for x in run(WHEEL,ps,("SR","R1","C3","I1","I2","wheel","T1","T2")): print("  ",x)
    print("next tooth: bar at 41 deg, wheel turned one step, plate lifted 12 mm"); p0=[]
    for e in np.linspace(0,9,7): p=pose_wheel(41,0,0,12.,e); p0.append(("%.1f"%e,{**p,"spin":p["fast"]}))
    for x in run(WHEEL,p0,("SR","R1","wheel","T1","T2")): print("  ",x)
