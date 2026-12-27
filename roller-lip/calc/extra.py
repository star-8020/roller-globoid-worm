from geom import *
for g in (.1,.3,.5): print("13.8 roller, gap at the inner end",g,"pitch %.3f"%pitch(13.8,1.,g),"rollers in the 568 mm load path about %.0f"%(568.1/np.mean([pitch(13.8,1.,g,np.radians(q)) for q in (0,7.5,15)])), "| 11.8:%.0f"%(568.1/np.mean([pitch(11.8,0.,g,np.radians(q)) for q in (0,7.5,15)])))
print("contact approach at 2000 MPa, um: %.1f"%(1e3*fk.d0q0(P)[0]))
f=lambda q:np.hypot(20*(200-148*np.cos(np.radians(q))),148); print("natural speed ratio 15 deg / throat %.3f; new form candidate 43 / 17 deg %.2f"%(f(15)/f(0),f(43)/f(17)))
print("ridge width top %.1f bottom %.1f"%tuple(7.07-2*(h*CO-(D/2+.05)*SI)*np.tan(pa)-2*.05/CO for h in (5.7,8.1)))
print("slot tool neck 3.4 x 15 carbide: %.1f N/um"%(3*600e3*np.pi*3.4**4/64/15**3/1e3))
