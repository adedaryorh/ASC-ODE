#include "adaptive.hpp"
#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;
// The explicit orbit stepper only calls evaluate.
class Orbit : public NonlinearFunction {
public:
  size_t dimX() const override {return 4;}
  size_t dimF() const override {return 4;}
  void evaluate(VectorView<> y,VectorView<> f) const override {
    constexpr double mu=.012277471;
    double x=y(0),z=y(1),u=y(2),v=y(3);
    double r1=std::pow((x+mu)*(x+mu)+z*z,1.5);
    double r2=std::pow((x-1+mu)*(x-1+mu)+z*z,1.5);
    f(0)=u; f(1)=v;
    f(2)=x+2*v-(1-mu)*(x+mu)/r1-mu*(x-1+mu)/r2;
    f(3)=z-2*u-(1-mu)*z/r1-mu*z/r2;
  }
  void evaluateDeriv(VectorView<> y,MatrixView<double> j) const override {
    constexpr double mu=.012277471;
    j=0.; j(0,2)=j(1,3)=1; j(2,0)=j(3,1)=1;
    j(2,3)=2; j(3,2)=-2;
    for(auto [dx,m] : {std::pair{y(0)+mu,1-mu},std::pair{y(0)-1+mu,mu}}) {
      double z=y(1),r=std::hypot(dx,z),r3=std::pow(r,3),r5=r3*r*r;
      j(2,0)+=m*(3*dx*dx/r5-1/r3); j(3,1)+=m*(3*z*z/r5-1/r3);
      j(2,1)+=3*m*dx*z/r5; j(3,0)+=3*m*dx*z/r5;
    }
  }
};
int main() {
  auto orbit=std::make_shared<Orbit>();
  BogackiShampine adaptive(orbit);
  const double period=17.0652166;
  Vector<> initial={.994,0,0,-2.0015851063790825};
  auto distance=[&](VectorView<> y){return 384000*std::hypot(y(0)-initial(0),y(1));};
  for(double tol : {1e-8,1e-9,1e-10,1e-11,1e-12}) {
    Vector<> y=initial;
    std::ofstream out("orbit.csv"); out<<"t,h,x,y\n0,0,.994,0\n"<<std::setprecision(16);
    auto counts=SolveODE_Adaptive(adaptive,period,.001,tol,tol,y,[&](double t,double h,VectorView<> state){
      out<<t<<','<<h<<','<<state(0)<<','<<state(1)<<'\n';
    });
    std::cout<<"orbit tol "<<tol<<" km "<<distance(y)<<" accepted "<<counts.accepted<<" rejected "<<counts.rejected<<'\n';
    if(distance(y)<=1) break;
  }
  auto rk=classicalRK4(orbit);
  for(int n=1024;n<=1048576;n*=2) {
    Vector<> y=initial;
    for(int i=0;i<n;i++) rk.doStep(period/n,y);
    std::cout<<"orbit RK4 "<<n<<" km "<<distance(y)<<'\n';
    if(distance(y)<=1) break;
  }
}
