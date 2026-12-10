#include "adaptive.hpp"
#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;
int main() {
  std::cout << "tolerance,error,steps\n" << std::setprecision(16);
  auto spring=std::make_shared<UnitSpring>();
  BogackiShampine bs(spring);
  for(double tol : {1e-5,1e-6,1e-7,1e-8}) {
    Vector<> y={1,0};
    auto counts=SolveODE_Adaptive(bs,2*std::numbers::pi,.1,tol,0,y);
    std::cout<<tol<<','<<std::hypot(y(0)-1,y(1))<<','<<counts.accepted<<'\n';
  }
}
