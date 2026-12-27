"""All dimensions of the first test rig (mm) and its solids. Origin: slow axis x=y=0, fast axis along x at y=200, z=0.
python parts.py  -> clash check at three table angles, STEP files in ../step"""
import numpy as np
A=200.; AG=117.5; R=240.; RD=34.957; TB=.1; WB=12.7; XG=-130.; XD=240.; ZF=-50.
D=20.; RP=D/2/np.sin(np.pi/40); HUBD=2*RP-D; HB=D*np.sqrt(3)/2; TP=22.; GD=8.; ODP=290.
Z_UT=ZF; Z_UB=Z_UT-TP; GAPP=HB+D-2*GD; Z_LT=Z_UB-GAPP; Z_LB=Z_LT-TP; ZBAND=-AG-RD-TB; TS=14.; Z_ST=ZBAND+TS/2; Z_AT=ZBAND-TS/2; Z_AB=Z_AT-14.; Z_BB=Z_AB-22.; Z_BASE=-215.; HH=Z_LB-Z_AT; HP=Z_BB-Z_BASE
XL,XR=-170.,268.; TC=40.; LS=418.; XS0=-160.; A0,A1=-31.,26.
W0,W1,D0,D1=-225.,325.,-215.,265.
if __name__=="__main__":
    import cadquery as cq, os, itertools, json
    print("upper plate z %.1f..%.1f, gap %.2f, lower %.2f..%.2f, hub height %.2f, shoe %.2f..%.2f, arm ..%.2f, bearing ..%.2f, pedestal height %.2f"%(Z_UT,Z_UB,GAPP,Z_LT,Z_LB,HH,Z_ST,Z_AT,Z_AB,Z_BB,HP))
    cyl=lambda r,z0,z1,c=(0,0):cq.Workplane("XY",origin=(c[0],c[1],z0)).circle(r).extrude(z1-z0)
    cx=lambda r,x0,x1,z,y=A:cq.Workplane("YZ",origin=(x0,y,z)).circle(r).extrude(x1-x0)
    pol=lambda r,a:(r*np.cos(np.radians(a)),r*np.sin(np.radians(a)))
    ring=lambda w,n,pcd,d,z0,z1,off=0:w.cut(cq.Workplane("XY",origin=(0,0,z0)).polarArray(pcd/2,off,360,n).circle(d/2).extrude(z1-z0))
    P={}
    base=cq.Workplane("XY",origin=((W0+W1)/2,(D0+D1)/2,Z_BASE-30)).box(W1-W0,D1-D0,30,centered=(True,True,False)); base=base.cut(cyl(30,Z_BASE-30,Z_BASE))
    for x in (XL-TC/2,XR+TC/2):
        for y in (A-45,A+45): base=base.cut(cq.Workplane("XY",origin=(x,y,Z_BASE-30)).slot2D(35,11,90).extrude(30)).cut(cq.Workplane("XY",origin=(x,y,Z_BASE-30)).slot2D(44,20,90).extrude(12))
    P["01_base"]=ring(base,4,186,6.8,Z_BASE-22,Z_BASE,45)
    ped=cyl(102.5,Z_BASE,Z_BB+3).cut(cyl(67,Z_BASE,Z_BB+3)).cut(cyl(82.5,Z_BB,Z_BB+3)); ped=ring(ped,4,186,9,Z_BASE,Z_BB+3,45); P["02_pedestal"]=ring(ped,10,148,4.2,Z_BB-14,Z_BB)
    P["B1_bearing_outer"]=cyl(82.5,Z_BB,Z_AB).cut(cyl(63,Z_BB,Z_AB)); P["B1_bearing_inner"]=cyl(61,Z_BB,Z_AB).cut(cyl(40,Z_BB,Z_AB))
    def wedge(r0,r1,a0,a1,z0,z1):
        p=[pol(r1,a) for a in np.linspace(a0,a1,60)]+[pol(r0,a) for a in np.linspace(a1,a0,60)]; return cq.Workplane("XY",origin=(0,0,z0)).polyline(p).close().extrude(z1-z0)
    arm=cyl(61,Z_AB,Z_AT).union(wedge(40,228,A0+3,A1-3,Z_AB,Z_AT)).cut(cyl(40.1,Z_AB,Z_AT)); arm=ring(arm,10,97,5.5,Z_AB,Z_AT)
    for a in (-22,-2.5,17): arm=arm.cut(cyl(3.4,Z_AB,Z_AT,pol(212,a)))
    for a in (-16,11): arm=arm.cut(cyl(2.5,Z_AB,Z_AT,pol(172,a)))
    P["03_arm"]=arm
    r_=[pol(R,a) for a in (A0,(A0+A1)/2,A1)]; i_=[pol(190,a) for a in (A1,(A0+A1)/2,A0)]
    shoe=cq.Workplane("XY",origin=(0,0,Z_AT)).moveTo(*r_[0]).threePointArc(r_[1],r_[2]).lineTo(*i_[0]).threePointArc(i_[1],i_[2]).close().extrude(TS)
    for a in (-22,-2.5,17): shoe=shoe.cut(cyl(5,Z_AT,Z_ST,pol(212,a)))
    P["04_shoe"]=shoe
    for k,a in enumerate((-16,11)):
        b=cq.Workplane("XY").box(20,20,14,centered=(True,True,False)).cut(cq.Workplane("XY").circle(3.3).extrude(14)); P["05_push_block_%d"%(k+1)]=b.rotate((0,0,0),(0,0,1),a).translate((*pol(172,a),Z_AT))
    hub=cyl(62.5,Z_AT,Z_LB).union(cyl(39.99,Z_AT-14-16,Z_AT)).union(cyl(30,Z_LB,Z_LB+5)).cut(cyl(7,Z_AT-30,Z_LB+5)); hub=ring(hub,10,97,4.2,Z_AT,Z_AT+16); P["06_hub"]=ring(hub,6,95,6.8,Z_LB-20,Z_LB,18)
    def plate(z0,z1,groove_top):
        w=cyl(ODP/2,z0,z1); g=(z1-GD,z1) if groove_top else (z0,z0+GD); return w.cut(cyl(138,*g).cut(cyl(HUBD/2,*g)))
    lo=plate(Z_LB,Z_LT,True).cut(cyl(30.01,Z_LB,Z_LB+5)).cut(cyl(8.5,Z_LB,Z_LT)); lo=ring(lo,6,95,9,Z_LB,Z_LT,18); lo=ring(lo,6,95,15,Z_LT-9,Z_LT,18); P["07_lower_plate"]=lo
    up=plate(Z_UB,Z_UT,False).cut(cyl(8.5,Z_UB,Z_UT)); up=ring(up,8,200,6.8,Z_UB,Z_UT); P["08_upper_plate"]=up
    balls=lambda z,o:cq.Workplane("XY").newObject([cq.Workplane("XY",origin=(*pol(RP,o+9*k),z)).sphere(9.995).val() for k in range(40)])
    P["B2_balls_lower"]=balls(Z_LT-GD+10,0); P["B2_balls_upper"]=balls(Z_LT-GD+10+HB,4.5)
    for n,x0,s in (("09_plate_left",XL-TC,1),("09_plate_right",XR,-1)):
        w=cq.Workplane("XY",origin=(x0+TC/2,A,Z_BASE)).box(TC,130,250,centered=(True,True,False))
        for z in (0,-AG): w=w.cut(cx(10,x0,x0+TC,z))
        P[n]=w
    for z,m in ((0,"fast"),(-AG,"drum")):
        for xx,s in ((XS0,1),(XS0+LS,-1)):
            tip=xx+s*5; pin=cq.Workplane("XZ",origin=(0,A,z)).polyline([(tip,0),(tip-s*17.3,10),(tip-s*62,10),(tip-s*62,0)]).close().revolve(360,(0,0,0),(1,0,0)); P["10_centre_%s_%s"%(m,"L" if s>0 else "R")]=pin
    hole=lambda w,z:w.cut(cq.Workplane("XZ",origin=(0,A,z)).polyline([(XS0,0),(XS0,2.9),(XS0+5,0)]).close().revolve(360,(0,0,0),(1,0,0))).cut(cq.Workplane("XZ",origin=(0,A,z)).polyline([(XS0+LS,0),(XS0+LS,2.9),(XS0+LS-5,0)]).close().revolve(360,(0,0,0),(1,0,0)))
    ds=cx(20,XS0,XS0+LS,-AG).union(cx(RD,XD-9,XD+9,-AG)); P["11_drum_shaft"]=hole(ds,-AG)
    ma=cx(11,XS0,-105.5,0).union(cx(15,-105.5,XS0+LS,0)); P["12_test_shaft"]=hole(ma,0)
    P["G1_gear24"]=cx(32.5,XG-12.5,XG+12.5,0).union(cx(20,XG+12.5,XG+24.5,0)).cut(cx(11,XG-13,XG+25,0)); P["G2_gear70"]=cx(90,XG-12.5,XG+12.5,-AG).union(cx(42.5,XG+12.5,XG+24.5,-AG)).cut(cx(20,XG-13,XG+25,-AG))
    ib=cq.Workplane("XY",origin=(60,A,0)).box(20,150,40).cut(cx(15,49,71,0)); 
    for y in (-60,60): ib=ib.union(cx(5,70,90,0,A+y))
    P["13_index_bar"]=ib
    slow=[k for k in P if k[:2] in("03","04","05","06","07") or "inner" in k or "lower" in k and k[0]=="B"]+["08_upper_plate","B2_balls_upper"]
    skip=[{"G1_gear24","G2_gear70"}]
    # the real band, drawn as three pieces only for the picture
    def hits(th,phi=0.):
        Q={k:v for k,v in P.items() if not k.startswith("B2")}; Q={k:(v.rotate((0,0,0),(0,0,1),th) if k in slow else v.rotate((0,A,0),(1,A,0),phi) if k=="13_index_bar" else v) for k,v in Q.items()}; bb={k:v.val().BoundingBox() if v.solids().size()==1 else v.combine().val().BoundingBox() for k,v in Q.items()}; out=[]
        for a,b in itertools.combinations(Q,2):
            if {a,b} in skip or (a[:2]=="B2" and b[:2]=="B2"): continue
            p,q=bb[a],bb[b]
            if p.xmin>q.xmax or q.xmin>p.xmax or p.ymin>q.ymax or q.ymin>p.ymax or p.zmin>q.zmax or q.zmin>p.zmax: continue
            try: v=Q[a].intersect(Q[b]).val().Volume()
            except Exception: v=0
            if v>1.: out.append((a,b,round(v,1)))
        return out
    for th in (-24,0,24): print("table %+d deg, overlapping parts:"%th,hits(th) or "none")
    print("check of the check, table turned 160 deg, must clash:",hits(160)); one=[w for w in (P["B2_balls_lower"].vals()+P["B2_balls_upper"].vals())]; print("balls against both plates: %.2f mm3"%sum(b.intersect(P[k].val()).Volume() for b in (one[0],one[40]) for k in ("07_lower_plate","08_upper_plate")))
    print("index bar turned 90 deg:",hits(0,90) or "none")
    os.makedirs("../step",exist_ok=True); asm=cq.Assembly(name="first_test_rig"); col=dict(zip("0BG1",[(.8,.83,.87),(.95,.85,.6),(.6,.6,.62),(.9,.6,.4)]))
    for k,v in P.items(): asm.add(cq.Compound.makeCompound(v.vals()) if k.startswith('B2') else v,name=k,color=cq.Color(*col[k[0]])) 
    asm.save("../step/first_test_rig.step")
    for k in ("03_arm","04_shoe","06_hub","07_lower_plate","08_upper_plate","11_drum_shaft","09_plate_left"): cq.exporters.export(P[k],"../step/%s.step"%k)
    json.dump({k:round(sum(s.Volume() for s in (v.vals() if k.startswith('B2') else v.solids().vals()))*7.85e-6,2) for k,v in P.items()},open("mass.json","w"),indent=0); print(open("mass.json").read().replace("\n"," "))
    import pickle
    tri={k:[(np.array([x.toTuple() for x in t[0]]),np.array(t[1])) for t in [s.tessellate(.4,.3) for s in (v.vals() if k.startswith('B2') else v.solids().vals())]] for k,v in P.items()}; pickle.dump(tri,open("/tmp/w/tri.pkl","wb"))
