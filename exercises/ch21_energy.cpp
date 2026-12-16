#include "functions.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;

int main() {
  auto rhs=std::make_shared<PendulumAD>();
  ExplicitEuler ee(rhs); ImplicitEuler ie(rhs); CrankNicolson cn(rhs);
  const double angle=.5;
  const double period=4*std::comp_ellint_1(std::sin(angle/2));
  int n=100000; double h=1000*period/n;
  std::ofstream out("energy.csv");out<<"t,explicit,implicit,cn,verlet\n"<<std::setprecision(16);
  Vector<> e={angle,0},i=e,c=e;
  double q=angle,v=0;
  auto E=[](double q,double v){return .5*v*v+1-std::cos(q);};
  for(int k=0;k<=n;k++) {
    if(k%10==0) out<<k*h<<','<<E(e(0),e(1))<<','<<E(i(0),i(1))<<','<<E(c(0),c(1))<<','<<E(q,v)<<'\n';
    if(k==n) break;
    ee.doStep(h,e); ie.doStep(h,i); cn.doStep(h,c);
    v-=.5*h*std::sin(q); q+=h*v; v-=.5*h*std::sin(q);
  }
}
