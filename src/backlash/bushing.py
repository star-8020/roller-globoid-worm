"""Worm shaft in plain bushings: friction, efficiency, and what clearance or wear does. Loads come from support-output.txt.
Axial load on the thrust face = tangential wheel load Fw. Assumed sizes: thrust-face mean radius 20 mm, shaft radius 15 mm, bushing span 100 mm."""
import numpy as np
from fewparts import Drive
r2, rth, rb, span, r1 = 75., 20., 15., 100., 25.
FX, FY, MZ = .95, .25, 1.0*r1                       # work load, undivided worm, in units of Fw (and mm)
R1, R2 = abs(FY/2 + MZ/span), abs(FY/2 - MZ/span)
def loss(i, mu_t, mu_r): return FX*mu_t*rth*i/r2, (R1+R2)*mu_r*rb*i/r2, 1.4*(.1*3/(4*r1)+.001)*r1*i/r2      # thrust, radial, rollers; relative to useful input torque
print(f"bushing reactions / Fw: {R1:.2f} and {R2:.2f}")
print("efficiency (%) of worm + supports; loss terms thrust / radial / rollers relative to useful torque")
for i in (20, 40):
    for mu in (.1, .05, .02, .005):
        a = loss(i, mu, mu); print(f"  ratio {i}, bushings only, mu {mu}: {100/(1+sum(a)):.0f}   ({a[0]:.2f} / {a[1]:.2f} / {a[2]:.2f}); driven backwards from the wheel: {max(0, 100*(1-sum(a))):.0f}")
    for mu in (.1, .05, .02, .005): a = loss(i, .004, mu); print(f"  ratio {i}, bushings + needle thrust bearing (0.004), mu {mu}: {100/(1+sum(a)):.0f}   ({a[0]:.2f} / {a[1]:.2f} / {a[2]:.2f})")
    a = loss(i, .002, .002); print(f"  ratio {i}, rolling bearings (0.002): {100/(1+sum(a)):.0f}")
print("preload share of radial load: undivided .15/.33 = %.0f %%, halves .11/.33 = %.0f %% of the preload pushes the worm away from the wheel" % (100*.15/.33, 100*.11/.33))
for kw, kind, nm in ((dict(i=20), "over", "undivided 20"), (dict(i=40), "over", "undivided 40"), (dict(i=20, halves=True), "slide", "halves 20"), (dict(i=40, halves=True), "slide", "halves 40")):
    D = Drive(**kw); p = D.setting(kind, .02); print("  "+nm+", worm moved away from the wheel after setting (radial wear or unseated clearance):", ", ".join(f"{e} um -> preload {D.balance(kind, p, .02, dy=-e*1e-3)[1].sum((1,2)).mean()/D.Fw:.2f}" for e in (0, 5, 10, 20)))
print("end play of the thrust faces adds to backlash at the pitch line 1:1; 20 um = %.1f arcmin of the wheel" % np.degrees(.02/r2*60))
