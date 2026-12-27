import sys; from mesh3 import *; from asm import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import os; os.path.exists('out/worm.vtp') and os.remove('out/worm.vtp'); rm=cache('worm'); wh=cache('wheel'); fig,ax=plt.subplots(1,2,figsize=(20,9))
for a_,zc in zip(ax,(0.,16.)):
    for L in section(xf(wh,mat(wheel_tr(0.))),(0,0,zc),(0,0,1)): a_.plot(L[:,0],L[:,1],'b',lw=1)
    for L in section(rm,(0,0,zc),(0,0,1)): a_.plot(L[:,0],L[:,1],'k',lw=1)
    a_.set_aspect('equal'); a_.set_xlim(-10,115); a_.set_ylim(-105,-25); a_.set_title(f'z={zc}')
plt.tight_layout(); plt.savefig('out/sec.png',dpi=70)
