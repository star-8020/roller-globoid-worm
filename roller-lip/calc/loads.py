"""Forces on a roller off the mesh, push of the free chain, rubbing between neighbours in the loaded zone. Rough; every assumption is named here."""
import numpy as np
RHO=7.81e-6; L,D,r=13.8,4.,51.; m=RHO*np.pi*4*L                 # kg
print("roller mass g %.2f"%(m*1e3))
for rpm in (100,660):
    w=rpm*np.pi/30; a=w*w*r/1e3; F=m*a; vw=w*.052; print(f"worm {rpm} rpm (wheel {rpm/20:.0f}): centrifugal {a:.0f} m/s2 = {a/9.81:.1f} g, {F:.3f} N; pushes away from raceway (sin16) {F*np.sin(np.radians(16)):.3f} N; surface speed {vw:.2f} m/s")
    # ridge reaction: moment about the seat edge. roller held at inner end by ridge edge (y=5.7) and outer slot wall (y=7.7), force at the centre y=1
    f=F*np.sin(np.radians(16)); print("   ridge force %.2f N, outer slot wall %.2f N"%(f*(7.7-1)/2.,f*(5.7-1)/2.))
    # free arc: rollers rub on the cover with their outer ends
    n=304/360*2*np.pi*51/4.76; q=F/4.76; 
    for mu in (.05,.1): R=51.; print(f"   mu {mu}: chain push at the end of a free arc {q*R*(np.exp(mu*np.radians(304))-1):.2f} N; cover rubbing loss, 4 loops x 3.8 arcs {mu*F*n*3.8*4*vw:.1f} W")
print("natural rolling speed: change per roller pitch, and gap closing during one loaded pass")
for qd in (3,8,12,15):
    q=np.radians(qd); rho=200-148*np.cos(q); s=lambda q_: np.hypot(20*(200-148*np.cos(q_)),148)/2; dq=4.76/rho/20; e=(s(q)-s(q-dq))/s(q); arc=2*np.radians(28)*rho; print(f"  wheel angle {qd}: {100*e:.2f} % per pitch, {1e3*e*arc:.0f} um over the whole {arc:.0f} mm pass")
T=765.; Ft=T/.148; Q=Ft/np.cos(np.radians(16))/5.; print("mean load per loaded roller at %d N m, 5 loaded: %.0f N"%(T,Q))
for mut in (.02,.05):
    for mus in (.05,.12):
        Fc=mut*Q*1.5                                        # push passed on by about 1.5 rollers
        for rpmw in (5,33):
            vc=20*rpmw*np.pi/30*.052/2; n=4; P=n*Fc*mus*2*vc; Pt=T*rpmw*np.pi/30; print(f"  traction {mut}, rubbing friction {mus}, wheel {rpmw} rpm: push {Fc:.0f} N, rubbing speed {2*vc:.2f} m/s, heat per contact {Fc*mus*2*vc:.1f} W, {n} contacts {P:.0f} W = {100*P/Pt:.1f} % of {Pt/1e3:.2f} kW")
