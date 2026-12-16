#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;

template<class Method>
void experiment(const char* name) {
  for(double rc : {1.,0.0001}) {
    auto circuit=std::make_shared<Circuit>(rc);
    Method solver(circuit);
    for(int n : {100,1000,2000}) {
      Vector<> y={0,0};
      double h=0.04/n;
      std::ofstream out(std::string(name)+"_rc_"+std::to_string(rc)+"_"+std::to_string(n)+".csv");
      out<<"t,voltage,exact\n"<<std::setprecision(16);
      for(int i=1;i<=n;i++) {
        solver.doStep(h,y);
        out<<i*h<<','<<y(0)<<','<<circuit->exact(i*h)<<'\n';
      }
    }
  }
}
int main() {
  experiment<ExplicitEuler>("explicit");
  experiment<ImplicitEuler>("implicit");
  experiment<ImprovedEuler>("midpoint");
  experiment<CrankNicolson>("cn");
}
