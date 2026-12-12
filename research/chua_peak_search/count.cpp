// Small collection of short return segments. All candidate roots are
// subsequently recomputed with matrix exponentials in Python.
#include <cmath>
#include <algorithm>
struct P {
  double x,y,z;
  P operator+(const P &v) const {return {x+v.x,y+v.y,z+v.z};}
  P operator*(double t) const {return {x*t,y*t,z*t};}
};
inline P field(P p,double b) {
  return {(9./7.)*(-2*p.x+3*std::clamp(p.x,-1.,1.)+7*p.y),p.x-p.y+p.z,-b*p.y};
}
extern "C" void shoot(int n, int steps, const double* initial, double* output){
  constexpr double h=.03;
  for(int i=0;i<n;++i) {
    double b=initial[3*i];
    P p={1.,initial[3*i+1],initial[3*i+2]};
    bool outer=false;
    int side=1, peaks=0,j=0;
    double prev=0.,tc=0.,ye=0.,ze=0.;
    for(int k=0;k<steps*260 && j<steps;++k){
      P u=field(p,b),v=field(p+u*(h/2),b),w=field(p+v*(h/2),b),r=field(p+w*h,b);
      P q=p+(u+(v+w)*2+r)*(h/6);
      if((u.x>0)!=(field(q,b).x>0)) ++peaks;
      if(!outer && std::abs(q.x)>=1.) {
        side=q.x<0 ? -1:1;
        double s=(side-p.x)/(q.x-p.x);
        P c=p*(1-s)+q*s;
        ye=c.y;ze=c.z;tc=h*(k+s);outer=true;
      } else if(outer && side*q.x<=1.) {
        double s=(side-p.x)/(q.x-p.x);
        P c=p*(1-s)+q*s;
        double t=h*(k+s);
        double* a=output+8*(steps*i+j);
        a[0]=side;a[1]=peaks;a[2]=ye;a[3]=ze;a[4]=tc-prev;a[5]=t-tc;a[6]=c.y;a[7]=c.z;
        outer=false;prev=t;++j;
      }
      p=q;
      if(std::abs(p.x)>10)break;
    }
  }
}
