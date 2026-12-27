from ex import *; from OCP.Bnd import Bnd_Box; from OCP.BRepBndLib import BRepBndLib
c=boole(BRepAlgoAPI_Common,moved(load(OD+'wheel.brep'),wt(0.)),load(OD+'worm.brep'))
for s in solids(c):
    b=Bnd_Box(); BRepBndLib.Add_s(s,b); v=b.Get(); X=np.array([[v[0],v[1],v[2]],[v[3],v[4],v[5]]]); m=X.mean(0); print(round(props(s),1),'x %.1f..%.1f y %.1f..%.1f z %.1f..%.1f'%(v[0],v[3],v[1],v[4],v[2],v[5]),'worm r %.1f wheel R %.1f'%(np.hypot(m[1],m[2]),np.hypot(m[0],m[1]+P['a'])))
