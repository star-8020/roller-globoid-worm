import sys; sys.argv=['x','none']
exec(open('build.py').read().split('if __name__')[0]); print('gam',repr(np.degrees(g.gam)))
D_=(f.H-g.H)*1e3; print('v',f.vv[::4]); 
for k,z in enumerate(f.z):
    if k%2==0: print(int(z),np.round(D_[k,::4]).tolist())
