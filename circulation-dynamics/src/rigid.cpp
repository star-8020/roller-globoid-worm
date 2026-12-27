// Second, separate calculation of the roller train: rigid bodies, no contact springs, exact Coulomb friction.
// Moreau time stepping: impulses found together by sweeping until neighbours do not penetrate and friction stays in its cone.
// Speeds of worm and wheel surfaces are worked out here from the roller position itself, not from circuit.py tables.
// g++ -O3 -march=native -ffast-math rigid.cpp -o rigid;  ./rigid in.bin n rpm torque turns warm dt sweeps mu_t mu_g mu_e mu_rr e
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <array>
using namespace std; typedef vector<double> D; struct V{double x,y,z;};
static V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};} static V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};} static V operator*(V a,double k){return{a.x*k,a.y*k,a.z*k};}
static double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;} static V cr(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};} static V un(V a){return a*(1/sqrt(dot(a,a)));}
int main(int c,char**a){ FILE*f=fopen(a[1],"rb"); int h[4]; double q[5]; fread(h,4,4,f); fread(q,8,5,f); int M=h[0],nd=h[1],ns=h[2],nt=h[3]; double L=q[0],dl0=q[1],ddl=q[2],Le=q[3],dsN=q[4],ds=L/M;
 D raw(7*M),T(nt),tab((size_t)nt*ns*nd); fread(raw.data(),8,7*M,f); fread(T.data(),8,nt,f); fread(tab.data(),8,tab.size(),f); fclose(f);
 int n=atoi(a[2]); double rpm=atof(a[3]),tq=atof(a[4]),turns=atof(a[5]),warm=atof(a[6]),dt=atof(a[7]); int sw=atoi(a[8]); double mt=atof(a[9]),mg=atof(a[10]),me=atof(a[11]),mr=atof(a[12]),er=atof(a[13]);
 int it0=0; for(int i=0;i<nt;i++) if(T[i]==tq) it0=i; double*N=&tab[(size_t)it0*ns*nd];
 const double m=M_PI*4*11.8*7.81e-9,PI=M_PI; double om=rpm*PI/30,Tt=60/fabs(rpm);
 vector<V> P(M),U(M),t(M),K(M),nn(M),e(M); D d0(M),d1(M);
 for(int i=0;i<M;i++){double*r=&raw[7*i];P[i]={r[0],r[1],r[2]};U[i]={r[3],r[4],r[5]};d0[i]=r[6];}
 for(int i=0;i<M;i++){int A=(i+1)%M,B=(i+M-1)%M,A2=(i+4)%M,B2=(i+M-4)%M;t[i]=un(P[A]-P[B]);K[i]=(P[A2]+P[B2]-P[i]*2)*(1/(16*ds*ds));nn[i]=un(cr(U[i],t[i]));e[i]=cr(nn[i],U[i]);d1[i]=(d0[A]-d0[B])/(2*ds);}
 auto I=[&](double s){double x=fmod(s,L);if(x<0)x+=L;return min(M-1,(int)(x/ds));};
 D s(n),v(n,0.),W(n,0.),pc(n,0.),pr(n,0.),pe(n,0.); vector<array<double,2>> pw(n,{0,0}),ph(n,{0,0});
 // even start
 {double lo=0,hi=2;for(int k=0;k<60;k++){double g=(lo+hi)/2,x=0;for(int i=0;i<n;i++)x+=d0[I(x)]+g;(x<L?lo:hi)=g;}double x=0;for(int i=0;i<n;i++){s[i]=x;x+=d0[I(x)]+lo;}}
 double psi=0,Pin=0,F1=0,Fm=0,flow=0,gmax=0,gm=0,load=0,vl=0,dev=0,lossK=0,pen=0; long cnt=0,nl=0,big=0; vector<long> H(4000,0); long NS=(long)((turns+.5)*Tt/dt);
 vector<int> ix(n); D Nn(n),Rn(n),Re(n),fe(n),vo(n),bias(n),c1(n),tu(n),e2(n),u2(n); vector<char> act(n);
 for(long k=0;k<NS;k++){double tm=k*dt,w=tm<Tt?om*tm/Tt:om,al=tm<Tt?om/Tt:0; psi+=w*dt; double cp=cos(psi),sp=sin(psi); bool hot=tm>=(warm+.5)*Tt;
  V Wv={w,0,0}; for(int i=0;i<n;i++){int j=ix[i]=I(s[i]);V p=P[j];
   V b=cr(Wv,cr(Wv,p))*-1.+cr(Wv,t[j]*v[i])*-2.+cr({al,0,0},p)*-1.+V{0,-9810*sp,-9810*cp}; vo[i]=v[i]; v[i]+=dt*dot(b,t[j]);
   V r=K[j]*(m*v[i]*v[i]+pc[i]/dt*d0[j])-b*m; Rn[i]=fabs(dot(r,nn[j]))*dt; Re[i]=fabs(dot(r,U[j]))*dt; c1[i]=dot(t[j],e[j]);tu[i]=dot(t[j],U[j]);
   Nn[i]=0;e2[i]=u2[i]=0; double x=fmod(s[i],L); if(x<0)x+=L; if(x<Le){double de=atan2(p.z,p.y)+psi-PI; de-=2*PI*round(de/(2*PI)); double y=(de-dl0)/ddl; int jy=(int)y,js=min(ns-2,(int)(x/dsN)); if(y>=0&&jy<nd-1){double g=y-jy,o=x/dsN-js; Nn[i]=dt*((N[js*nd+jy]*(1-g)+N[js*nd+jy+1]*g)*(1-o)+(N[(js+1)*nd+jy]*(1-g)+N[(js+1)*nd+jy+1]*g)*o);}
    if(Nn[i]>0){V pw_={p.x,p.y*cp-p.z*sp,p.y*sp+p.z*cp}; V rel=cr({0,0,-w/20},pw_-V{0,-200,0})-cr(Wv,pw_); V rb={rel.x,rel.y*cp+rel.z*sp,-rel.y*sp+rel.z*cp}; e2[i]=dot(rb,e[j]);u2[i]=dot(rb,U[j]);}}
   }
  for(int i=0;i<n;i++){int o=(i+1)%n;double g=s[o]+(o?0:L)-s[i]-d0[ix[i]]; act[i]=g<=max(0.,-(vo[o]-vo[i])*dt*1.5)+1e-4; double rv=vo[o]-vo[i]*(1+d1[ix[i]]); bias[i]=(rv<-5&&pc[i]==0?er*rv:0)+(g<0?max(.05*g/dt,-(1+.02*fabs(om)*27)):g/dt); if(hot){gmax=max(gmax,g);pen=min(pen,g);} if(!act[i])pc[i]=pr[i]=0;}
  // warm start: apply last impulses
  for(int i=0;i<n;i++){ if(Nn[i]==0)ph[i]={0,0}; }
  for(int i=0;i<n;i++){int o=(i+1)%n; v[i]+=(-pc[i]*(1+d1[ix[i]])+pe[i]+c1[i]*(pw[i][0]+ph[i][0])+tu[i]*(pw[i][1]+ph[i][1]))/m; v[o]+=pc[i]/m; W[i]+=2/m*(-pw[i][0]+ph[i][0]+pr[i]); W[o]+=2/m*pr[i];}
  for(int z=0;z<sw;z++) for(int y=0;y<n;y++){int i=z%2?n-1-y:y,o=(i+1)%n; double cc=c1[i],uu=tu[i],k1=(cc*cc)/m+2/m,k2=uu*uu/m+1e-9/m;
   auto disc=[&](array<double,2>&p,double a1,double b1,double lim){double x=p[0]-a1/k1,yv=p[1]-b1/max(k1,k2),r=sqrt(x*x+yv*yv); if(r>lim){x*=lim/r;yv*=lim/r;} double dx=x-p[0],dy=yv-p[1];p={x,yv};return array<double,2>{dx,dy};};
   {auto d=disc(pw[i],cc*v[i]-W[i],uu*v[i],mt*Nn[i]+mg*Rn[i]);v[i]+=(cc*d[0]+uu*d[1])/m;W[i]-=2/m*d[0];}
   if(Nn[i]>0){auto d=disc(ph[i],cc*v[i]+W[i]-e2[i],uu*v[i]-u2[i],mt*Nn[i]);v[i]+=(cc*d[0]+uu*d[1])/m;W[i]+=2/m*d[0];}
   {double x=max(-me*Re[i],min(me*Re[i],pe[i]-m*v[i])),d=x-pe[i];pe[i]=x;v[i]+=d/m;}
   if(act[i]){double q1=1+d1[ix[i]],rv=v[o]-v[i]*q1+bias[i],x=max(0.,pc[i]-rv*m/(1+q1*q1)),d=x-pc[i];pc[i]=x;v[i]-=d*q1/m;v[o]+=d/m; double l=mr*pc[i],g=max(-l,min(l,pr[i]-(W[i]+W[o])*m/4)),dd=g-pr[i];pr[i]=g;W[i]+=2/m*dd;W[o]+=2/m*dd;}}
  double fm=0,gb=0; for(int i=0;i<n;i++){s[i]+=dt*v[i];fm=max(fm,pc[i]/dt);}
  if(hot){cnt++;for(int i=0;i<n;i++){int o=(i+1)%n;flow+=v[i];gb=max(gb,s[o]+(o?0:L)-s[i]-d0[ix[i]]);if(Nn[i]>20*dt){nl++;load+=Nn[i]/dt;vl+=max(fabs(c1[i]*v[i]-W[i]),fabs(c1[i]*v[i]+W[i]-e2[i]));} Pin+=(ph[i][0]*e2[i]+ph[i][1]*u2[i]);} gm+=gb;F1+=fm;Fm=max(Fm,fm);H[min(3999,(int)fm)]++;}
  if(s[0]>=L)for(auto&x:s)x-=L; else if(s[0]<-L)for(auto&x:s)x+=L;}
 long cu=0,j=0;for(;j<4000&&cu<.99*cnt;j++)cu+=H[j]; double A=fabs(om); int k0=ix[0];
 printf("n=%d rpm=%g torque=%g flow_mm_per_rad=%.4f loaded=%.3f slip_pct=%.3f drag=%.4f Fmean=%.2f F99=%ld Fmax=%.1f gapmean=%.3f gapmax=%.3f pen=%.4f force_N=%.0f\n",n,rpm,tq,flow/cnt/n/om,(double)nl/cnt,100*vl/max(1L,nl)/A/27,Pin/dt/cnt/A/1e3,F1/cnt,j,Fm,gm/cnt,gmax,pen,load/cnt);}
