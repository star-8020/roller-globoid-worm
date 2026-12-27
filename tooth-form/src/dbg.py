import sys; from mesh3 import *; from asm import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, os
os.system('rm -f out/worm.vtp out/wheel.vtp'); rm=cache('worm'); wh=cache('wheel'); fig,ax=plt.subplots(1,3,figsize=(24,9))
for a_,zc in zip(ax,(5.,20.,28.)):
    for l,c in((0,'b'),(6,'c'),(10,'r'),(14,'m')):
        for L in section(xf(wh,mat(wheel_tr(0.,l))),(0,0,zc),(0,0,1)): a_.plot(L[:,0],L[:,1],c,lw=1)
    for L in section(rm,(0,0,zc),(0,0,1)): a_.plot(L[:,0],L[:,1],'k',lw=1.3)
    a_.set_aspect('equal'); a_.set_xlim(45,115); a_.set_ylim(-105,-45); a_.set_title(f'z={zc}')
plt.tight_layout(); plt.savefig('out/dbg.png',dpi=60)
