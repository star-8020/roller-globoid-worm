"""Compact search: starts 1-3, one or two roller rows, worm radius capped. Square axis, sloped flanks, tooth and thread thickness enforced."""
import store
import cm2t; from cm2t import *
cm2t.TAP=.15
ROW={'5x15.8':(5.,14.4),'4x13.8':(4.,12.4),'3x11.8':(3.,10.4),'2r4x11.8':(4.,20.8),'2r4x7.8':(4.,13.2),'2r3x9.8':(3.,17.)}
Z={5.:(36,38,36),4.:(42,42,42),3.:(48,48,48)}
def go(J):
    z1,z2,rn,RO,k=J; D,L=ROW[rn]; C=(z2/z1,z2,D,L,-1,0.); c0=cm2t.cost3; a0=148+RO-14-L/2*.3; s=[a0,150-(L-14)/2*.6,-5,0,9,19,20,29,27]
    def f(y):
        v=v0+SC*y; x=c0(v,C,'V',1.,rmin=min(40.,RO-28))
        if x<999: x+=max(0,build(np.clip(v,LB,UB),C,nt=4,ns=4).rout-RO)*80
        return x
    v0=np.array(s,float); es=cma.CMAEvolutionStrategy(np.zeros(9),.35,dict(seed=k+1,popsize=11,maxiter=60,verbose=-9)); es.optimize(f); v=np.clip(v0+SC*es.result.xbest,LB,UB); f_=build(v,C); o=f_.run(200,seed=4); T=np.abs(o[:,0]); ls,sh=metrics(f_,o); two=2 if rn[:2]=='2r' else 1
    return dict(z1=z1,z2=z2,row=rn,RO=RO,v=v,C=C,f=es.result.fbest,T=T.mean(),p5=np.percentile(T,5),n=o[:,1].mean()*two,nmin=o[:,1].min()*two,rpm=f_.rpm,rin=f_.rin,rout=f_.rout,x=max(abs(f_.x0),abs(f_.x1)),loss=ls,room=extra(f_,'V',f_.LR,D,z2),a=v[0],taper=f_.taper)
if __name__=="__main__":
    J=[]; k=0
    for RO in eval(sys.argv[1]):
        for z1 in(1,2,3):
            for rn in eval(sys.argv[2]):
                D=ROW[rn][0]; z2={5.:36,4.:42,3.:48}[D]; J.append((z1,z2,rn,RO,k)); k+=1
    R=[]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(go,J):
            R.append(r); print('Ro%d z1=%d %-9s z2=%d i=%.1f | n %.1f (min %d) T %.0f / %.0f rpm %.0f | a %.0f worm r %.0f-%.0f x %.0f loss %.1f room %.1f'%(r['RO'],r['z1'],r['row'],r['z2'],r['z2']/r['z1'],r['n'],r['nmin'],r['T'],r['p5'],r['rpm'],r['a'],r['rin'],r['rout'],r['x'],r['loss'],r['room']),flush=True)
    store.dump(R,sys.argv[3])
