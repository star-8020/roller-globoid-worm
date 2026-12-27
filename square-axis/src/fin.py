import store
from el2 import *
c=cand(); R=store.load('c7.pkl'); g=lambda k,n:((R[k]['v'],R[k]['C'],'V',0),n); c['J']=g(3,2); c['K']=g(1,1)
J=[(n,c[n],.008,12) for n in 'GJFKE']
if __name__=="__main__":
    Q={}
    with ProcessPoolExecutor(4) as ex:
        for n,e,r in ex.map(job,J): Q[n]=r; print(n,'T %.0f/%.0f n %.1f K %.0f rest %.1f rpm %.1f D %.0f L %.0f'%(r['T'],r['p5'],r['n'],r['K'],r['n0'],r['rpm'],2*r['rout'],2*r['x']),flush=True)
    store.dump(Q,'fin.pkl')
