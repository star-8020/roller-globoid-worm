import sys; sys.argv=['x','none']
exec(open('build.py').read().split('if __name__')[0])
d2=np.abs(np.diff(g.H,2,axis=0)); print('z rough',[(v,d2[:,k].max().round(4)) for k,v in enumerate(f.vv) if k%6==0]); d3=np.abs(np.diff(g.H,2,axis=1)); print('v rough by z',[(int(z),d3[k].max().round(4)) for k,z in enumerate(f.z) if k%8==0])
from OCP.BRepCheck import BRepCheck_ListOfStatus
print(Rr(np.linspace(0,33,12)).round(2),[props is not None])
