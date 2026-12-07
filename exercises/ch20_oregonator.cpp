#include "adaptive.hpp"
#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;
class Oregonator : public NonlinearFunction {
  static constexpr double a=1.34,b=1.6e9,c=8e3,d=4e7;
public:
  size_t dimX() const override{return 5;}
  size_t dimF() const override{return 5;}
  void evaluate(VectorView<> y,VectorView<> f) const override {
    double r1=a*y(0)*y(1),r2=b*y(1)*y(2),r3=c*y(0)*y(2),r4=d*y(2)*y(2),r5=y(4);
    f(0)=-r1-r3+r4; f(1)=-r1-r2+r5; f(2)=r1-r2+r3-2*r4;
    f(3)=r1+2*r2+r4; f(4)=r3-r5;
  }
  void evaluateDeriv(VectorView<> y,MatrixView<double> j) const override {
    double A=a*y(1),B=a*y(0),C=b*y(2),D=b*y(1),E=c*y(2),F=c*y(0),G=2*d*y(2);
    j=0.;
    j(0,0)=-A-E; j(0,1)=-B; j(0,2)=-F+G;
    j(1,0)=-A; j(1,1)=-B-C; j(1,2)=-D; j(1,4)=1;
    j(2,0)=A+E; j(2,1)=B-C; j(2,2)=-D+F-2*G;
    j(3,0)=A; j(3,1)=B+2*C; j(3,2)=2*D+G;
    j(4,0)=E; j(4,2)=F; j(4,4)=-1;
  }
};
int main() {
  auto chem=std::make_shared<Oregonator>();
  ImplicitEuler ie(chem); Vector<> nodes={1./3,1};
  auto [a,b]=computeABfromC(nodes);
  ImplicitRungeKutta radau(chem,a,b,nodes);
  StepperPair pair(ie,radau,1); BogackiShampine explicitPair(chem);
  for(bool stiff : {true,false}) {
    Vector<> y={.05,1e-4,1e-10,.1,1e-4};
    std::ofstream out(stiff?"chem_implicit.csv":"chem_explicit.csv");
    out<<"t,c1,c2,c3,c4,c5\n0,.05,.0001,1e-10,.1,.0001\n"<<std::setprecision(16);
    double last=0;
    auto counts=SolveODE_Adaptive(stiff?static_cast<EmbeddedTimeStepper&>(pair):explicitPair,
       300,1e-4,1e-12,1e-4,y,[&](double t,double,VectorView<> values){
         if(t-last>=.02 || t==300) {
           last=t;out<<t;
           for(size_t j=0;j<5;j++) out<<','<<values(j);
           out<<'\n';
         }
       });
    std::cout<<"Oregonator "<<(stiff?"implicit":"explicit")<<" accepted "<<counts.accepted<<" rejected "<<counts.rejected<<std::endl;
  }
}
