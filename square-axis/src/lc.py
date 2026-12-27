import store
from el2 import *
R=store.load('L1.pkl'); S=store.load('L3.pkl'); J=[('L1-%d'%k,((R[k]['v'],R[k]['C'],'V',0),1),.008,16) for k in(4,5,1)]+[('L3-4',((S[4]['v'],S[4]['C'],'V',0),1),.008,16)]
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex:
        for n,e,r in ex.map(job,J): print(n,'T %.0f/%.0f n %.1f min %d K %.0f rest %.1f rpm %.1f D %.0f L %.0f'%(r['T'],r['p5'],r['n'],r['nmin'],r['K'],r['n0'],r['rpm'],2*r['rout'],2*r['x']),flush=True)
