"""20:1 drive of the first test: gears 24:70 (m 2.5), one drum r 35, one steel band 12.7 x 0.1, sector R 240, one weight.
All errors are given at the tooth flank: radius 148 mm, times cos 16 deg x cos 8.1 deg."""
import numpy as np
E=206e3; R,r,t,b=240.,35.,.1,12.7; g=70/24; L=200.; FL=148*np.cos(np.radians(16))*np.cos(np.radians(8.1)); G=9.81
um=lambda rad: rad*FL*1e3
if __name__=="__main__":
    print("ratio with neutral line of the band: %.4f (sector 240.00, drum turned to %.3f)"%(g*(R+t/2)/((R+t/2)*g/20),(R+t/2)*g/20-t/2))
    print("slow axis 1 arcsec = %.2f um at the flank, fast axis 1 arcsec = %.3f um"%(um(np.pi/648000),um(np.pi/648000)/20))
    turn=330.; print("drum may turn about %.0f deg before the band meets its own clamp: slow axis %.1f deg (+-%.1f)"%(turn,turn*r/R,turn*r/R/2))
    W=10*G; T=W*145/R; k=E*b*t/(L+30); print("weight 10 kg on r 145: band pull %.0f N = %.0f MPa; bending on the drum %.0f MPa; twist of 90 deg over 200 mm, edge %.0f MPa; sum at the edge %.0f MPa"%(T,T/(b*t),E*t/(2*r),E*(b/2*np.pi/2/L)**2/2,T/(b*t)+E*t/(2*r)+E*(b/2*np.pi/2/L)**2/2))
    print("band stiffness %.0f N/mm; at the tooth %.1f N/um"%(k,k*(R/148)**2/1e3))
    for tq in (1.,3.,6.): print("  bearing friction torque %.0f N m: band stretch %.1f um at the flank if constant; a scatter of 20 %% leaves +-%.2f um"%(tq,um(tq*1e3/R/k/R),um(.2*tq*1e3/R/k/R)))
    print("drum radius wrong by 10 um: %.1f um over 30 deg -> cured by moving the sector %.0f um on its hub"%(um(np.radians(30)*.01/r),.01*R/r*1e3))
    th=np.radians(np.linspace(-20,20,201)); 
    for e in (.02,.07,.2):                     # sector moved by e along the middle of its arc: lever arm R + e cos(th)
        z=e*np.sin(th)/R; q=np.polyfit(th,z,1); print("  sector moved %.2f mm: over 30 deg %.1f um, left over after a straight fit +-%.2f um"%(e,um(e*np.radians(30)/R),um(np.abs(z-np.polyval(q,th)).max())))
    print("sector radius wavy: +-10 um with one wave in 18 deg -> +-%.2f um; steady change of 20 um over 30 deg -> bow %.2f um"%(um(.01/R*np.radians(18)/(2*np.pi)),um(.02/R*np.radians(30)/8)))
    print("drum off centre 1 um -> +-%.2f um, one wave per %.0f deg of slow axis"%(um(.001/R),360*r/R))
    print("band thickness 1 um different along its length -> %.2f um over 30 deg"%um(np.radians(30)*.0005/r))
    print("pinion 24 (r 30): N5 limit +-9.5 um -> +-%.2f um once a worm turn; 1 um off centre -> +-%.2f um"%(um(.0095/30/20),um(.001/30/20)))
    print("gear 70 (r 87.5): N5 limit +-12.5 um -> +-%.2f um, one wave per %.1f worm turns; 1 um off centre -> +-%.2f um"%(um(.0125/87.5/(R/r)),g,um(.001/87.5/(R/r))))
    print("one single tooth off by 6 um on the pinion -> %.2f um"%um(.006/30/20))
    print("table bearing runout 5 um: seen over 30 deg only, x0.26 -> about +-%.1f um"%(5*.26/2*np.cos(np.radians(16))))
    print("sector 1 deg C warmer than the drum -> %.2f um over 30 deg; everything warmer together -> 0"%um(np.radians(30)*11.5e-6))
    print("drum shaft 40 mm dia, 430 long, band pull 60 N 40 mm from the end: sag at the drum %.2f um (constant)"%(60*40**2*390**2/(3*E*np.pi*40**4/64*430)*1e3))
    print("drum bottom at z %.1f with the shaft at -117.5"%(-117.5-r-t/2))
