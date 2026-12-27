from simple import *
X0=np.array([11.0,d(3.15),39.,22.3,41.5,147.4,14.0])
def j2(J):
    k,x0,s,it,sg,tip=J; S=SC6.copy(); S[1]*=20/k[1]; b=(1e9,x0)
    es=cma.CMAEvolutionStrategy(np.zeros(7),sg,dict(seed=s+1,popsize=10,maxiter=it,verbose=-9)); es.optimize(lambda y: evs(x0+S*y,k,tip)); return k,x0+S*es.result.xbest,es.result.fbest
def rep2(k,v):
    o=discrete(simp(v,k,True),nph=60); a,i,z2,D,L,w=k; print(f"a{a} i{i:.2f} D{D} L{L} w{w} z{z2} | b{v[0]:.2f} skew {np.degrees(v[1]):.3f} t0 {v[2]:.1f} range {v[3]:.1f}-{v[4]:.1f} r2 {v[5]:.2f} z0 {v[6]:.1f} | T {o[:,0].min():.0f}/{o[:,0].mean():.0f} rollers {o[:,1].min():.0f}/{o[:,1].mean():.1f} >30% {o[:,2].min():.0f}/{o[:,2].mean():.1f} tip {tipT(v[0],v[4],v[5],z2,D,L+2.8):.1f} rpm {4000/np.hypot(i*(a-v[5]*np.cos(d(v[4]))),v[5])*30/np.pi:.0f}",flush=True)
def sc(i): y=X0.copy(); y[1]*=20/i; return y
S2=dict(A=[((200,20,40,4,10.4,56.),X0,0,26,.2,.2),((200,20,40,4,10.4,66.),X0,1,26,.2,.2),((200,20,40,4,10.4,46.),X0,2,26,.2,.2),((200,20,40,4,10.4,56.),X0,3,26,.35,.2)],
 B=[((200,40/3,40,4,10.4,56.),sc(40/3),0,26,.3,.2),((200,10,40,4,10.4,56.),sc(10),1,26,.3,.2),((190,20,40,4,10.4,56.),X0+[-4,d(1),0,0,0,0,0],2,26,.3,.2),((190,40/3,40,4,10.4,56.),X0*[1,1.5,1,1,1,1,1]+[-4,d(1.5),0,0,0,0,0],3,26,.3,.2)],
 C=[((200,20,40,5,10.4,56.),X0,0,26,.25,.2),((200,16,32,5,14.4,56.),sc(16),1,26,.25,.2),((200,24,48,4,10.4,56.),sc(24),2,26,.25,.2),((220,20,40,4,10.4,56.),X0+[8,-d(1),0,0,0,0,0],3,26,.3,.2)])
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(j2,S2[sys.argv[1]]))
    for k,v,f in R: rep2(k,v)
    pickle.dump(R,open(f'simple2{sys.argv[1]}.pkl','wb'))
