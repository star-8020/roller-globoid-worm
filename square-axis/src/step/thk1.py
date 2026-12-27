import sys; sys.argv=['x','wheel']
import os; I=os.environ['OPT']=='H'
if I: from boI import *
else: from bo import *
R=np.linspace(-LH-1.2,LH+1.2,13)+f.r2; z=np.linspace(-HW,HW,32); TH=np.array([[float(g.thick(r,zz)) for r in R] for zz in z]); pickle.dump((z,R,TH),open(OD+'thk.pkl','wb')); print(N,'tooth thickness: at z=0 tip..root',TH[16][[12,6,0]].round(1),'thinnest at the face edge',TH[[0,31]][:,[12,6,0]].round(1).tolist())
