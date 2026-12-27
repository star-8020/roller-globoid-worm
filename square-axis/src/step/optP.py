"""Option parameters, chosen with OPT=<name>."""
import store
import os,json,numpy as np
N=os.environ.get('OPT','ref'); O=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'opts.json')))[N]; P={k:O[k] for k in('a','r2','i','z2','gdeg','b','t0','lo','hi','z0','w')}
if 'D' in O: P.update(D=O['D'],L=O['L'])
LH=O.get('LH',5.9); TIP=O.get('TIP',4.); HW=P['w']/2; TP=min(P['r2']+LH+1.2,159.5); AR=P['a']-138.; LO,HI=P['lo'],P['hi']; QA,QB=LO-13.,HI+6.
EC=O.get('EC',3.); WT=O.get('WT',3.3); RIN=O.get('RIN',0.); XB0=O.get('XB0',P['r2']*np.sin(np.radians(LO))-5.5); XB1=O.get('XB1',P['r2']*np.sin(np.radians(HI))+6.9); NZ=63; KT=O.get('KT',int(P['z2']/6)); SH=O.get('SH',22.5); CUTS=tuple(np.linspace(QA+5,QB-5,8)); OD=os.path.join(store.OUT,N+'_')
