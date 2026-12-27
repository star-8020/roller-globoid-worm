from pins import *; from verify import run
for w,zc,b,sk,t0,lo,hi,r2 in ((56,3.6,9.53,3.224,25.14,18.8,42.8,147.47),(56,3.5,9.5,3.25,25,18.5,42.5,147.5),(56,0,9.5,3.25,25,18.5,42.5,147.5),(62,0,9.5,3.25,25,18.5,42.5,147.5),(62,0,9.5,3.25,25,18.5,42.5,147.)):
    k=(200,20,40,4,10.4,w); v=np.array([b,d(sk),t0,lo,hi,r2,zc]); show6(k,v); run(200,r2,20,40,d(sk),b,t0,lo,hi,4,10.4,w,zc=zc)
    m=mk(v,k,True)
    for zp in ((0,),(-15,0,15),(-24,-12,0,12,24),tuple(np.arange(-28,29,4))): m2=withpins(m,zp); o=discrete(m2,nph=40); print('   worm ground at z',zp if len(zp)<8 else 'every 4 mm','T %.0f/%.0f rollers %.0f/%.1f'%(o[:,0].min(),o[:,0].mean(),o[:,1].min(),o[:,1].mean()),'lowest gap um %.0f'%(1e3*m2.G.min()))
