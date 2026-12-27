# Hourglass worm gear with tapered teeth and two recirculating roller rows: technical disclosure

- Type: defensive publication. The content is disclosed so that anyone may make and use it.
- Disclosed by: GitHub account star-8020 / Date: 2026-12-27
- Korean version: [DISCLOSURE.ko.md](DISCLOSURE.ko.md)
- Keywords: hourglass worm, globoid worm, double-enveloping worm, recirculating roller, roller worm gear, backlash removal, preload, machine tool rotary table, worm and rack, helical rack, concave rack, linear drive, single-start worm, multi-start worm, internal gear wheel
- Use: intended for rotary and tilting tables of machine tools; other positioning devices are possible.

**[calculated]** marks what the code in `src/` shows. **[proposed]** marks structure that has been neither built nor tested. No prototype exists.

**Contributions:** recirculating the rollers through the worm, laying rollers on both flanks of tapered teeth made in one piece with the wheel, using two raceway loops to carry load in both directions and remove backlash, the variant in which one loop is shifted about the wheel axis and clamped, plain bushings and the smallest number of parts are the ideas of the person disclosing them. The preload by thicker rollers in one loop, the calculations, drawings, other variants and text were prepared with the help of an AI tool.

## 1. Structure
The teeth (3) are one piece with the wheel (2) and become narrower towards their tips. On each of the two inclined flanks of a tooth lies a row of cylindrical rollers (4a, 4b), with the roller axis along the flank in the direction of the tooth height. The two rows recirculate separately through return holes (6) in the hourglass worm (1). One row carries load in one direction, the other row in the opposite direction.

The worm is one undivided part. Slightly thicker rollers in one of the two rows remove the backlash and apply a preload (section 5). Plain precision bushings support the worm shaft; axial play is set by pushing one bushing and clamping it. There is no bearing for the adjustment and no moving tooth.

Worm raceways, wheel teeth and rollers are all made of hardened high-grade bearing steel (for example SUJ2 or 100Cr6) **[proposed]**. Because the contact rolls, the wheel does not need the bronze of a sliding worm gear. The wheel may be smaller than the table it drives.

![Structure](figures/fig1_one_piece.png)

1 hourglass worm, 2 wheel, 3 tapered tooth in one piece with the wheel, 4a and 4b roller rows, 5 worm groove, 6 return hole, 8 cover (may be part of the housing), 9 turn-round at the end

## 2. Groove geometry [calculated]
Let z be the wheel axis and let the worm axis run in the x direction through (0, a, 0). The wheel pitch radius is r2, the worm throat radius r1 = a - r2 and the ratio i. At wheel angle θ the pitch radius of the worm is ρ(θ) = a - r2 cosθ.

The roller axis passes through the pitch point, is perpendicular to the relative velocity of worm and wheel there, and is inclined to the wheel radius by the flank angle. Carrying this line into worm coordinates (rotation by -iθ about the worm axis) for all θ gives the mid-surface of the groove. The worm flank and the tooth flank are its parallel surfaces, one roller radius to either side.

- **Flank angle:** if half the wrap angle exceeds the flank angle, the groove wall leans inwards at the ends of the worm, which makes machining and assembly difficult. Half the wrap angle is therefore kept at or below the flank angle.
- **Undercut:** in the example the smallest radius of curvature of the worm flank is more than 35 times the roller radius, so no undercut occurs.
- **Tooth width:** ±18° and ±28° around the worm gave almost the same torque (centre distance 200 mm). Wider teeth add hardly any loaded rollers.

## 3. Recirculation [proposed]
![Circuit](figures/fig2_circuit.png)

- At the end of the groove the rollers turn round in a channel of the end cap (9) and come back through a hole (6) drilled directly in the worm. The figure shows one of the two circuits. A divided worm (section 5.2) has one circuit in each half.
- The end caps must be small enough to clear the wheel teeth. The rollers therefore first descend towards the return hole inside the end of the worm body and then turn round.
- Where no tooth faces the rollers, the cover (8) retains them. Lips of the worm groove may also hold the roller ends.
- The ends of the worm are longer in circumference than the throat, by 10 % for a wrap of ±15° and 18 % for ±20° **[calculated]**. The row is not filled completely but leaves this much free space, or the spacers have clearance.
- The roller ends are crowned by 5 to 10 µm. This costs 8 to 16 % of the capacity but avoids edge stress **[calculated; edge stress itself was not]**.

## 4. How much load it carries [calculated]
With teeth fixed to the wheel, the arc of the worm groove tilts relative to the tooth as the wheel turns. The remaining difference in curvature is (sin θm - sin θ)/ρ, where θm is half the wrap angle. Of the rollers that face one tooth only about 1 to 3 therefore carry load; all teeth in mesh together have about 3 to 9 loaded rollers.

![Flank shape needed as the wheel turns](figures/fig8_tilt_en.png)

The figure comes from a separate 3-D coordinate calculation at a centre distance of 200 mm. While one tooth travels from one end of the worm to the other, the flank shape that the roller row asks for changes by about 1.4 mm at the edges of the tooth (±17 mm). Rollers can make up only some ten µm by deforming, so no choice of a fixed flank shape gives contact over a wide face throughout the mesh.

![Gap](figures/fig3_gap.png)

For a centre distance of 100 mm, 592 combinations of roller diameter and length, flank angle, wrap, number of teeth and worm diameter were compared. The table gives the wheel torque in N·m of the better designs, after the shapes of tooth flank and worm raceway were searched for torque, at a contact pressure of 2000 MPa for rollers and 2100 MPa for balls. Taking this pressure as a basis for long service is an assumption.

| Arrangement | Ratio 20 | Ratio 40 |
|---|---|---|
| **Main arrangement: tapered teeth, rollers, undivided worm** | 97 (rollers 3 × 9 mm) | 153 (rollers 2 × 6 mm) |
| Same with tooth errors of ±5 µm | 95 | 67 |
| Variant: tapered teeth, rollers, divided worm (one half per direction) | 90 | 124 |
| Tapered teeth, one row of balls | 53 | 21 |
| Pivoted shoes, rollers (section 6) | 755 | 772 |

At the static limit (4000 MPa for rollers) the torque is about 1350 N·m with the whole worm and, at ratio 40, about 850 N·m with one half.

![Torque](figures/fig4_capacity.png)

**Where it fits:** a sliding double-enveloping worm gear of the same centre distance has a catalogue rating of 1219 to 1261 N·m and a thermal rating without fan of 471 to 563 N·m (Winsmith D-90, 1750 rpm). The present arrangement does not replace a reducer for high torque. It carries 1.8 to 7.4 times the torque of the same arrangement with balls. It suits positioning drives of moderate torque in which backlash has to be set to a small value.

**Efficiency:** the main arrangement is not more efficient than a sliding hourglass worm gear. Sliding of the rollers themselves is small, 3 to 8 % of the surface speed, but the flanges of the plain bushings take the axial force of the worm in sliding contact. Depending on lubrication (friction coefficient 0.1 to 0.02) the calculated efficiency is 57 to 85 % at ratio 20 and 39 to 74 % at ratio 40 (rollers 3 × 3 mm). The sliding worm gear of the same catalogue reaches 85 to 88 % and 78 to 81 %. A smaller flange radius or a thin thrust bearing for the axial force improves this.

## 5. Load in both directions and removal of backlash
### 5.1 Main arrangement: slightly thicker rollers in one loop
![Preload by thicker rollers](figures/fig5_oversize.png)

The worm is undivided. One loop (4a) holds rollers of the nominal diameter; the other loop (4b) holds selected rollers that are a few µm thicker. Each tooth is squeezed by its own two rows, which removes the backlash and applies a preload. One row carries load in one direction and the other row in the opposite direction, and both use the whole worm. No moving adjustment part is needed.

**Fitting [proposed]:** both loops are filled with the same rollers and the backlash at the wheel is measured. It is converted into roller diameter (about 1.1 µm at the pitch circle per µm of diameter), the preload is added, and the rollers of one loop are exchanged for a sorted set of that diameter. If wear produces play, a thicker set is fitted. If rollers of the wanted diameter group cannot be bought, both loops get the same rollers and one raceway of the worm is ground less, so that the two raceways stand closer together by the same amount. The effect is the same and no part is added.

**Effect of the preload [calculated]:** the preload closes inside worm and teeth and puts no mean thrust on the bushings. The values are for a centre distance of 100 mm. The extra diameter is counted from the diameter at which the backlash just disappears.

| Extra diameter | Ratio 40: preload, pressure, stiffness | Ratio 20: preload, pressure, stiffness |
|---|---|---|
| 0 µm | 0 N, 0 MPa, 2.8 N·m/arcsec | 0 N, 0 MPa, 1.0 N·m/arcsec |
| 4 µm | 380 N, 1110 MPa, 16 N·m/arcsec | 170 N, 890 MPa, 6 N·m/arcsec |
| 6 µm | 750 N, 1360 MPa, 21 N·m/arcsec | 340 N, 1100 MPa, 7 N·m/arcsec |
| 10 µm | 1760 N, 1820 MPa, 29 N·m/arcsec | 820 N, 1490 MPa, 10 N·m/arcsec |

Up to 6 µm the torque available at 2000 MPa is not reduced. At ratio 40 it falls from 8 µm on and is about half at 10 µm. The stiffness is that of the roller contacts alone near zero load, without the deformation of worm and wheel. Rollers entering and leaving the contact make the wheel deviate by about 1 to 2 arcsec at ratio 40 and 20 to 40 arcsec at ratio 20 (the example with 20 teeth). If the tooth errors are as large as the extra diameter, the preload differs greatly from tooth to tooth, so tooth accuracy matters.

**Axial direction [proposed]:** thicker rollers remove only the play between worm and wheel. Axial play of the bushings still appears as backlash, so one flanged bushing is pushed axially until its clearance is right and is then clamped.

### 5.2 Variant: one half of a divided worm shifted about the wheel axis and clamped
![One bushing shifted and clamped](figures/fig7_clamp_en.png)

The worm is divided at its throat and each half carries one roller loop. The raceways of the two loops face the throat and grip the wheel teeth from both sides, so one loop carries load in one direction and the other loop in the opposite direction. The bushing (7) of the fixed half (1) is fixed in the housing. The bushing of the adjustable half (2) sits in a block (8) that rests on an arc seat (10) centred on the wheel axis and is held by clamp bolts (9). Numerals in section 5.2 are those of Figure 7.

**Condition:** the adjustable half must be supported by its own bushing in the shifted position and spin about its own axis. The variant does not work if both halves are rigidly tied to one shaft and one of them is tilted.

**Adjustment [proposed]:** the bolts are loosened, the block is pushed along its seat with a set force, the worm is turned a few times, and the bolts are tightened while the force remains. The part moves only during adjustment. No bearing is added for it.

**Contact is kept [calculated]:** turning the adjustable half together with its own spin axis about the wheel axis by δ is the same as turning the wheel by -δ, so the mesh is unchanged at every worm angle. At a = 100 mm, removing 20 µm of backlash takes 0.92 arcmin, which at the bushing (60 mm from the throat) is 27 µm along the worm and 16 µm away from the wheel. A straight seat along the tangent of the arc gives the same result; a straight seat parallel to the worm axis closes the teeth by 19.2 to 20.4 µm. If instead the adjustable half were tilted while tied to the shaft of the fixed half, the closing would vary between 20 and 33 µm in every worm turn.

**End play [calculated]:** the tooth reactions push the two halves outward against the flanges of their bushings, so axial bushing clearance is removed together with the backlash and no thrust bearing is needed. In return the flanges carry the wheel reaction in sliding contact: at ratio 20 the efficiency is 57, 72 and 85 % for friction coefficients of 0.1, 0.05 and 0.02 (mean flange radius 20 mm).

**Joint between the halves [proposed]:** a short pilot on the fixed half fits a bore in the adjustable half, and a tongue and slot on the end faces carry the torque. The joint must slide axially and allow a small tilt.

**Variants [proposed]:** arc seat, sloped straight seat, straight seat parallel to the worm axis, or a block with slots only; pushing by screw, wedge, eccentric pin, spring or hydraulic pressure; spline, key, disc coupling, or a thin disc-shaped neck in a one-piece worm instead of the tongue; turning the adjustable half about the worm axis and locking it; two worms around the wheel, one of them shifted with its housing about the wheel axis and clamped.

The figures in section 5.2 were calculated for rollers of 3 × 3 mm, a flank angle of 20° and a wrap of ±20°. At ratio 40 the efficiency for the same friction coefficients is 39, 56 and 74 %.

## 6. Variants [proposed]
1. **Removal of backlash:** see section 5.2 and the variants named there. In the main arrangement the preload may also be produced by machining the spacing of the two grooves or the tooth thickness differently instead of by different roller diameters.
2. **Moving teeth:** if each tooth is a shoe that can turn about an axis parallel to the wheel axis and about the wheel radius, 4.5 to 5.3 of the 5.6 rollers per tooth carry load, against 1.1 to 2.0 with fixed teeth (rollers 3 × 3 mm) **[calculated]**. The torque rises about fivefold, at the price of one shoe and pivot per tooth. The rollers may also circulate inside the shoe.

   ![Shoe variant](figures/fig6_shoe_assembly.png)
3. **Rolling elements:** crowned, tapered, spherical or needle rollers, or balls, with or without spacers or a cage.
4. **Return path:** holes drilled in the worm, grooves in a shaft inside the worm, channels in end caps, or a channel outside the worm.
5. **Worm and wheel:** several starts, shaft angles other than 90°, sector wheels, internal meshing.
6. **Support:** plain bushings, thrust bearings or rolling bearings.
7. **Several worms:** two or more equal worms around one wheel, driven together, to raise stiffness and torque.
8. **Combined drive:** a direct-drive motor is also fitted to the wheel. For fast turning the worm is withdrawn along the wheel radius and the motor turns the table; for milling, indexing and holding the worm is engaged again and carries the load. Emptying the rollers without withdrawing the worm, or uncoupling by a clutch, is included.

## 7. Example dimensions
### 7.1 Ratio 40, centre distance 100 mm [geometry only; strength of teeth and threads not examined]
| Item | Value |
|---|---|
| Centre distance / wheel pitch radius / worm throat radius | 100 / 75 / 25 mm |
| Teeth, worm starts | 40, 1 |
| Flank angle, wrap | 15°, ±15° |
| Rollers | 2 mm diameter, 6 mm long |
| Tooth thickness (pitch line / tip) | 4.0 / 2.1 mm |
| Tooth width | ±16° around the worm |
| Number of rollers | about 300 per row |
| Preload | rollers of one row 4 to 6 µm thicker than the diameter at which the backlash disappears |

The parts are one wheel, one worm, two end caps, a cover, two bushings, a clamp and the rollers. Ratio 20 with 3 × 9 mm rollers needs fewer rollers, about 190 per row.

### 7.2 First prototype: wheel 320 mm, one worm [calculated, not built]
![Prototype dimensions](figures/fig9_prototype.png)

The dimensions suit needle rollers that are on sale (4 mm diameter, 11.8 mm long, flat ends, 100Cr6). The contact length of a roller is assumed to be 10.4 mm. Coordinates of tooth flank and worm raceway are in `points/`, STEP models in `step/`. Both surfaces are exactly what the 20:1 motion generates, with no profile correction. Numerals in the figure: 1 worm, 2 wheel, 3 end cap, 4 flanged bushing, 5 and 6 roller rows, 7 return slots, 8 cover.

**Correction:** the tooth flank coordinates first published were wrong by up to about 0.3 mm and have been replaced. The torque was recalculated with straight rollers and changed from about 850 to about 765 N·m. The tip thickness in the drawing is the value before the correction.

**Correction 2 (2026-12-27):** the roller layout in the first assembly STEP (`assembly-320_pure-motion.zip`) cannot be built. The centre spacing is about 4.05 mm, but the axes of neighbouring rollers lean toward each other, so the ends of 167 of the 184 pairs in each circuit overlap. With a spacing that varies along the path, each circuit holds 162 rollers, 648 in all, with at least 0.1 mm between rollers. The new assembly is `step/assembly-320_circulation-162.zip`; the calculation is in [circulation/](circulation/README.ko.md) (Korean). Torque, life and deflection below were calculated with the overlapping layout and have to be recalculated. The load path holds 11 to 14 % fewer rollers, so the torque is estimated at about 660 to 680 N·m.

![Assembly](figures/fig10_assembly.png)

| Item | Value |
|---|---|
| Centre distance, ratio, teeth, worm starts | 200 mm, 20:1, 40, 2 |
| Wheel outside / pitch diameter / width | 320 / 296 / 56 mm |
| Worm pitch radius at the throat, body length | 52, 92 mm |
| Flank angle, wrap, angle of the tooth around the worm | 16°, ±15°, ±28° |
| Tooth thickness (pitch / tip) | 7.07 / 3.8 mm |
| Return path | 4 slots of 4.2 × 12.2 mm |
| Rollers | 162 in each of 4 loops (the first value, about 195, cannot be built because the rollers overlap) |
| Preload | raceways 12 µm closer together |

- **Torque:** about 765 N·m at 2000 MPa at the weakest moment (overlapping layout; about 660 to 680 N·m estimated after correction 2), less with manufacturing errors.
- **Life:** line-contact formula of ISO 281, about 6.3 million wheel revolutions at 500 N·m and 1.5 million at 1000 N·m (90 %).
- **Speed:** wheel 33 rpm at the catalogue limit of 4 m/s for roller guides.
- **Teeth:** nominal bending stress at the root about 55 MPa at 2000 N·m, without stress concentration.
- **Circuits:** one per start and flank, so four. All rollers of a groove travel the same way, so circuits cannot share a return path.
- **Still open:** where no tooth faces the rollers they have to be kept from tipping into the middle of the groove; the cover only stops them outwards. A tool cannot reach the return inlet of a one-piece worm, so it is machined from the open end face and closed with a plug. With a 92 mm body the walls at both ends are thin. The STEP models are for checking the layout.

### 7.3 Larger size for roughing without a clamp [calculated]
Deflection at the cut was estimated for 5 kN at a radius of 400 mm (2000 N·m). The axial support of the worm was assumed to have 1500 N/µm at a centre distance of 200 mm; table bearing and servo are not included.

| Arrangement | Torque at which the other roller row lifts off | Deflection |
|---|---|---|
| Wheel 320 mm, 1 worm (section 7.2) | 330 to 1410 N·m | 67 to 78 µm |
| Wheel 280 mm, 2 worms | 830 to 2940 N·m | 35 to 44 µm |
| Wheel 420 mm, 1 worm, rollers 6 × 18 mm | 1550 to 5320 N·m | 21 to 25 µm |

The ranges are for an extra diameter (or closer spacing) of 0.2 to 0.4 % of the roller diameter. With about half the support stiffness (700 N/µm) the deflection is about 1.4 times as large. The 420 mm wheel carries about 3500 N·m at 2000 MPa; for manufacture its rollers have to be matched to a size on sale. Whether the raceways suffer false brinelling when the table stands still under vibration has to be tested.

### 7.4 Grinder that generates worm and wheel by the gear ratio [calculated and proposed, not built]
![Grinder](figures/fig11_grinder.png)

Two axes, standing for the wheel axis and the worm axis, are set at the centre distance of 200 mm and tied mechanically at 20:1. With a grinding pin in the place of a roller, the real meshing motion is repeated, so worm and wheel can be ground on one machine without profile correction. Reproducing the motion by the gear ratio is the idea of the person disclosing it; the details were prepared with the help of an AI tool.

- **Pin:** an 8 mm pin offset sideways by the difference in radius grinds the surface of a 4 mm roller with a form error of about 0.7 µm or less.
- **Worm:** the worm turns between two centres and the pin turns with the swing axis. One pass finishes one raceway.
- **Wheel:** a holder with the pin takes the place of the worm and rocks by ±40°. With the pin at three places, 15°, 10.5° and 6° of wrap, about 3 µm of material remains.
- **20:1:** a pair of spur gears (2.5:1) and a drum with steel bands (8:1). A worm gear, or angle encoders with motors, can also tie the axes.
- **Tooth spacing:** an index plate of 40 equal balls in contact is moved one ball at a time.

### 7.5 Tooth form that engages more rollers [calculated, not built]
![Rollers under load compared](tooth-form/loaded_rollers.png)

The roller rows are placed only on the flanks facing outward at both ends of the worm (24 to 43° from the throat), and the worm axis is tilted 3.4° from square to the wheel axis. In this zone the curvature of the roller row as seen from the tooth stays nearly constant, so several rollers touch one fixed flank together. Wheel and worm are each in one piece; one end of the worm carries load in one direction and the other end in the opposite direction. With neighbouring rollers 0.1 mm apart, the mean number of loaded rollers rose from 5.3 to 12.7 and the mean torque from 1,080 to 2,060 N·m (2000 MPa) in the calculation. The worm becomes 215 mm long and 209 mm in diameter. Return path and roller retention have not been drawn for this form. Details: [tooth-form/](tooth-form/).

### 7.6 Lip in the groove that holds the rollers [calculated, not built]
![Section through the lip](roller-lip/lip_section.png)

The middle of the groove floor is raised to form a lip, and about 2 mm of the inner end of each roller sits in the narrow slot between lip and raceway. Where no tooth faces the roller, it can tilt only about 3° (5° with tolerances added up). The lip is part of the worm, so no part is added. It does not stop neighbouring rollers from rubbing or from skewing in the direction of travel; wedge-shaped spacers between neighbouring rollers, held by the same lip, are proposed for this. Details: [roller-lip/](roller-lip/).

### 7.7 Return path with the turns in rotating end caps [proposed, design in progress]
Only straight return slots, running from end face to end face, are cut in the one-piece worm. The turns joining raceway and slot are open channels in the inner faces of two end caps that rotate with the worm, and the end faces of the worm close these channels. No hidden machining remains, and the rollers are filled in with one cap removed. Variants: return through a stationary cover outside the worm, and return between a bored worm and a separate shaft. Details: [return-path/](return-path/).

### 7.8 Detailed end cap return path [calculated and modelled, not built]
![Worm end and cap](end-cap/worm_end_and_cap.png)

This geometry is for the first tooth form. The turns are cut 5 to 9 mm deep into the end faces of the one-piece worm and are fully open toward the end. An identical cap covers each end. Four raised lands on the cap close the channels, and a tongue at the end of each land enters the mouth of the straight return slot and turns the rollers. The cap is located by its lands, fixed by screws and the bearing nut, and rotates with the worm. 162 rollers per circuit fit without overlap, and the cap clears the wheel by 0.5 mm. Details: [end-cap/](end-cap/).

### 7.9 Roller circulation without a spacing device [calculated, not tested]
One circuit of the first tooth form was calculated step by step in time. The variable spacing does not hold by itself and the gaps gather in a few places, but no jam occurred in either direction of rotation, at start, sudden stop or reversal. 162 rollers per circuit are recommended. At 33 rpm of the wheel, the rollers of the unloaded circuit skid when the torque exceeds about 500 N·m. Details: [circulation-dynamics/](circulation-dynamics/).

### 7.10 Other forms under comparison [screening calculation, not built]
Based on the form of section 7.5, a worm divided into two identical rings on a straight shaft is also proposed. One ring is turned round; one of them is turned slightly about the worm axis to remove backlash and is then clamped. The inner end faces become accessible, so end caps can be fitted at both ends of each roller track. Forms with 5 × 15.8 mm rollers and 32 teeth, a short slim worm, half the tilt, and a square axis with thicker rollers were also compared. Details: [form-options/](form-options/).

### 7.11 Linear drive with a rack [calculated and modelled, not built]
![Worm and rack](rack/rack_and_worm.png)

![Sections and gap](rack/sections_and_gap.png)

A one-piece rack replaces the wheel and gives linear motion. The worm is cylindrical and parallel to the travel, and the rollers recirculate through the worm as in the forms above. The rack teeth are helical, inclined by the lead angle of the worm. Driving a rack, using a helical rack, and the concave rack that wraps the worm as if a rectangular block had been cut with a hob are the ideas of the person disclosing them; calculations, dimensions and details were prepared with the help of an AI tool.

**Main form: concave rack wrapping the worm.** The flanks of the rack teeth are screw surfaces with the same lead as the worm, that is, a lengthwise slice of a long nut. The relative motion of worm and rack is that same screw motion, so the distance between the two flanks equals the roller diameter everywhere and every roller inside the wrap bears along its whole length. The axes of the cylindrical rollers lie in the direction of the tooth height, with one row on each of the two flanks of a tooth. The two rows recirculate separately and each carries one direction of load.

**Example:** worm pitch radius 40, outside diameter 91, load-carrying length 110 mm, two starts, lead 44 mm (9.9°), tooth pitch 22 mm, flank angle 15°, rollers 4 × 11.8 mm, rack block 84 × 48 mm, wrap ±45°.

- **Rollers and thrust:** about 13 rollers bear on each tooth and about 65 on five teeth. At 2000 MPa the thrust is about 145 kN with even sharing and about 125 kN when stretching of the worm and bending of the teeth are included; at 1000 MPa it is 32 to 36 kN. At this size the shaft bearings are the first limit.
- **Speed and torque:** 941 rpm and 41 m/min at the roller limit of 4 m/s; 70 N·m for 10 kN of thrust. Back-driving efficiency of the mesh alone is about 95 %.
- **Compared with flat flanks:** a flat-flank helical rack on the same worm is touched by one to three rollers per tooth, each on part of its length, and carries about 6 kN; a commercial helical rack (module 10, 19.53°) about 3 kN. Teeth square to the travel with the worm axis tilted by the lead angle give the same contact.
- **Assembly:** the worm can be lowered straight in with its rollers if half the wrap A satisfies tan A < tan(flank angle) / sin(lead angle), about ±50° in the example. With more wrap it is screwed in from the end of the rack.
- **Backlash:** slightly thicker rollers in one row, or a worm divided in two, one part of which is shifted along or turned about the axis and then clamped. With a cylindrical worm the contact stays complete after either adjustment.
- **Manufacture [proposed]:** a hob with the form of the worm including its rollers turns while the block advances by one lead per revolution; thread milling is also possible. After hardening, the flanks are ground by the same screw motion. Rack pieces may also be obtained by grinding the raceways inside a tube and slitting it lengthwise. For long travel, pieces are cut obliquely along a tooth space and joined end to end.
- **Circulation [proposed]:** both ends of every roller track lie at the ends of the worm, so the end caps of section 7.8 can be used at both. A cap for this worm has not been drawn yet.
- **Variants [proposed]:** moving worm with fixed rack and the reverse, curved and ring-shaped racks, racks wrapping the worm by more than half a turn and long nuts, two worms on one rack, worms on opposite sides of a rack, a tilted worm axis, long racks joined from pieces, and balls, barrel-shaped or tapered rollers.

Details: [rack/](rack/).

### 7.12 Candidates for the first prototype: compact worms K and L, axis square to the wheel [calculated and modelled, not built]
![Compact and thick worms](square-axis/compact_and_thick_worms.png)

Forms F to L, all with the worm axis square to the wheel axis and with wheel and worm each in one piece, were compared for the number of rollers sharing the load, and the choice was narrowed to K and L. As in section 1, one roller row lies on each flank of a tooth, and the two rows of one worm groove face each other and recirculate separately. Engaging more rollers on a square axis, keeping the worm compact, the single-start worm with one roller row per flank, and rolling up the concave rack are the ideas of the person disclosing them; dimensions, calculations and the other forms were prepared with the help of an AI tool.

**Why it works [calculated]:** the roller axis is inclined by about 10 to 12° to the wheel radius, the pitch point is placed 5 to 7 mm to one side of the middle of the wheel width, and the worm covers about 20° of the wheel to either side. Several rollers on several neighbouring teeth then touch together. The two flanks of a tooth have the same shape, turned by half a revolution about the radial line through the middle of the wheel width.

| Item | K | L |
|---|---|---|
| Starts / teeth / ratio | 2 / 40 / 20:1 | 1 / 38 / 38:1 |
| Centre distance / wheel outside diameter / wheel width | 203.60 / 320 / 62 mm | 194.25 / 320 / 62 mm |
| Rollers, contact length used | 4 × 13.8, 12.4 mm | 4 × 13.8, 12.4 mm |
| Point on the reference roller axis (tangential, radial, axial) | 0, 151.53, -5.50 mm | 0, 153.15, -5.35 mm |
| Direction of the reference roller axis (tangential, radial, axial) | 0.152, 0.985, 0.082 | 0.163, 0.980, 0.112 |
| Wheel angles covered by the roller track | -20.3 to 19.7° | -19.2 to 19.5° |
| Tooth thickness, tip / middle / root | 6.0 / 7.9 / 9.8 mm | 6.3 / 8.2 / 10.2 mm |
| Worm outside diameter × body, mass with shaft | 136 × 108 mm, 8.4 kg | 113 × 109 mm, 5.6 kg |
| Roller tracks, rollers per track (without the return path) | 4, 158 | 2, 219 |
| Loaded rollers, mean | 8.7 | 6.9 |
| Wheel torque, mean / weak moments (lowest 5 %) | 1,680 / 1,350 N·m | 1,390 / 1,080 N·m |
| Mesh stiffness at 1,000 N·m | 139 N·m/arcsec | 119 N·m/arcsec |
| Highest wheel speed at 4 m/s of the rollers | 31 rpm | 20 rpm |

The raceway of the worm is generated as in section 2: the reference roller axis is held to the tooth and carried into worm coordinates while wheel and worm turn at their ratio. Its trace is the surface in which the roller axes lie, and the raceway is the surface one roller radius away. The tooth flank is the envelope of the rollers on that raceway. The torque is for a contact pressure of 2000 MPa and includes a preload from rollers 8 µm oversize on one flank, roller compression and the bending of teeth and threads; shaft and bearing deflection are not included. A second method with rigid teeth gave 1,540 / 1,250 N·m for K and 1,220 / 860 N·m for L.

**Other forms [calculated and modelled]:** F is a thick three-start worm (201 mm, 21 kg, 2,460 / 1,870 N·m). G has two rollers side by side on each flank (about 23 loaded rollers). H puts a barrel-shaped worm inside a ring wheel with internal teeth. J is a compact worm with two rollers side by side on each flank (about 17 loaded rollers, 1,990 / 1,470 N·m). Worms between hourglass and cylinder were also calculated: the closer to a cylinder, the more rollers touch, but only on part of their length, and the torque falls.

**Wheel made by rolling up the concave rack [calculated]:** the concave rack of section 7.11 is rolled into a ring that meshes with an hourglass or cylindrical worm on the outside, or with a barrel-shaped worm on the inside. On a turning wheel a flank that produces torque cannot stay in contact everywhere as it does on a rack. About 9 rollers share the load at a pitch diameter of 320 mm and about 16 at 1,200 mm, against about 62 on the straight rack.

**Setting the backlash [calculated]:** play and preload are set with rollers sorted by diameter in steps of 2 µm. The worm is moved toward the wheel only as a last adjustment, by no more than 0.01 mm, and then clamped. A shift of 0.01 mm lowers the mean torque by 15 to 19 %, and one of 0.03 mm by nearly half. The centre distance is held to about ±0.01 mm.

**Variants [proposed]:** one to four starts; one or several rollers side by side on each flank; worms between hourglass and cylinder; barrel-shaped worms with internally toothed wheels; other divisions of the pitch between tooth and thread; and combinations with the lip of section 7.6 and the end caps of section 7.8. Both ends of every roller track come out at the end faces of the worm, so end caps can be fitted, but caps and return paths have not been drawn for these dimensions.

Details, STEP files and the ideas that were dropped: [square-axis/](square-axis/) (Korean with an English summary).

## 8. Method and limits
Worm and wheel are rigid and only the rollers deform (two contacts, Palmgren's formula). Tooth strength and life were estimated only for the size in section 7.2. In the results of section 4 the relief of the worm raceway depends only on the position on the worm, so the raceway is the envelope of the tooth. The surfaces of section 7.2 have no relief, and the STEP surfaces agree with the calculated points within 1 µm. **Deformation of shaft and bushings, edge stress, temperature, noise and vibration were not calculated, and nothing has been tested.** Balls were given a contact angle of 45° and a groove conformity of 0.54. The tooth flank is the best shape found from several starting points, not a proven optimum; the torque varies by about 10 % with the search. The geometry agreed with a separate 3-D closest-point calculation within 0.3 µm and the capacity with a separate simple calculation within 1 %.

## 9. Related prior art
Hourglass worms with balls returned through the worm body are disclosed in US3468179A, US4006646A, CN1039090A, CN2429687Y, CN2495852Y and CN212297433U. WO2006082934A1 states that rollers may be used instead of balls in such a worm, and DE102012001065B3 discloses a worm with recirculating rollers or barrels and an external return channel, including an hourglass variant. Separate circuits for the two load directions are disclosed, with balls, in DE102013007462A1 (two worm sections, shim adjustment) and JP7450307B1 (return on the wheel side). CN105889421B discloses a separator wheel that spaces the balls. For backlash adjustment, split worms whose parts are shifted axially or rotated relative to each other (US5237886A, CN1039090A, CN102734389A, DE2117520C3), hourglass worms divided by load direction (CN113153979B, CN113175497B), a split wheel whose halves are rotated relative to each other about the wheel axis (US5934144A) and displacement of a whole cam toward the follower wheel (US6324943B1) are known. In contrast, this document describes tapered teeth made in one piece with the wheel, each of whose two inclined flanks is in line contact with its own row of cylindrical rollers, both rows recirculating separately through an hourglass worm that is either one piece or two halves on a common shaft. Backlash is removed by turning one half about the worm axis and locking it, by selecting different roller diameters for the two rows (main arrangement), by moving the worm toward the wheel in this arrangement (corrected in section 7.12: suitable only as a last adjustment within 0.01 mm), or by shifting one roller circuit together with its own bushing along an arc about the wheel axis and clamping it there. Variants with teeth formed as shoes pivoting about two axes to share the load, and with rollers recirculating inside such a shoe, are also described. US4651586A discloses roller carriers that turn about a radial axis of the wheel.

**Prior art for the rack form (section 7.11):** a screw or worm that returns its balls internally and travels along an elongate partial nut or concave rack is known. US3333484A (1967) discloses an elongate segmental nut fixed to a machine bed and a screw whose balls return through a bore inside it; EP0092331A1 (1983) a half-round ball rack made of pieces joined end to end, with worms that return the balls internally; SU1270465A1 (1986) a ball rack that embraces the screw by more than half. A concave rack whose teeth are segments of a nut is found without rolling elements in the hydrostatic drive of US3448631A. US3494215A discloses, for a worm wheel with balls, two independent ball circuits pressing on both sides of one tooth, and US4665765A tapered needles circulating on both flanks of a worm thread. US3720115A discloses a worm and rack with studs turning in fixed bearings, and a worm in two parts for backlash adjustment. US8272289B2 is a roller screw whose cylindrical rollers recirculate through the nut and are preloaded by oversize rollers. In contrast, section 7.11 describes cylindrical rollers in line contact with both flanks of tapered teeth, one row on each, both rows recirculating separately through a one-piece worm that engages a concave helical rack. This combination was not found in a search on 2026-12-27, but the search cannot be regarded as complete.

Catalogue: Winsmith D-90 Type DE, https://www.winsmith.com/wp-content/uploads/D90_TYPE_DE_Catalog_190I-2.pdf
