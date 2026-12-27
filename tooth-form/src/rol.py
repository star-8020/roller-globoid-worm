"""Every roller that faces a tooth, coloured by its load, for one worm position. Also checks the STEP flank against the rollers."""
import pickle,sys; from mesh3 import *; from asm import wheel_tr,M,P,turn,AXW; import numpy as np, vtk
def frames(f_): r,o=pickle.load(open(f_,'rb')); return r,o
if __name__=="__main__":
    for n in ('pres_r.pkl','final_r.pkl'):
        r,o=frames(n); c=[(i,int(x[1]),round(x[0]),round(o[i][4]*57.296,2)) for i,x in enumerate(r)]; print(n,'mean',r[:,1].mean(),c[::4])
