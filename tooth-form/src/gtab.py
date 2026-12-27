import sys; sys.argv=['x','none']
exec(open('build.py').read().split('if __name__')[0])
y=np.array([-6.,-3,0,3,6,8.5])
for qd in (18,22,26,30,34,38,41,43,45):
    t=np.radians(qd); p,U,N=strip(t,y); A=p-N*2; ps=np.arctan2(-A[:,2],-A[:,1]); rh=np.hypot(A[:,1],A[:,2]); run=back2(ps,rh,t+np.radians(np.arange(-3,3.01,.3)))-A[:,0]; L=[back2(ps,rh,t+np.radians(np.array([-1.2,-.6,0,.6,1.2])),l)-A[:,0] for l in(3,6,9,12,15,18)]
    print(qd,'run',run.round(1),'lift',np.max(L,0).round(1),'| pitch to next raceway',(strip(t+tp,y)[0][:,0]-p[:,0]).round(1), 'rho',rh.round(0))
