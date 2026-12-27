# compliance idea on E: same rollers, extra spring behind the raceway or tooth (factor on the local approach)
import gen; from gen import *
src=open('gen.py').read()
for fac in (1.,2.,4.):
    ns={}; exec(compile(src.replace("dl=7.68e-5*Q0**.9/L**.8",f"dl={fac}*7.68e-5*Q0**.9/L**.8").replace("cache=True,","").replace("(cache=True)","").split('if __name__')[0],'x','exec'),ns); f=ns['F'](200,16,32,148,0,.1,16,1,-20,20,-27,27,D=5.,L=14.4); o=f.run(40); T=np.abs(o[:,0]); print('spring factor',fac,say(f,o),'stiffness N m per arcsec %.0f'%(T.mean()/(o[:,4].mean()/4.848e-6)))
