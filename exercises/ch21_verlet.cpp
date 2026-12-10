#include "../mechsystem/mass_spring.hpp"
#include "../mechsystem/Newmark.hpp"
#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;

#include "../mechsystem/verlet.hpp"

int main() {
  constexpr int n=4;
  MassSpringSystem<1> system; auto left=system.addFix({{0}});
  for(int i=1;i<=n;i++) {
    auto next=system.addMass({1,{double(i)}});
    system.addSpring({1,1,{left,next}}); left=next;
  }
  auto right=system.addFix({{n+1.}}); system.addSpring({1,1,{left,right}});
  const double omega=2*std::sin(n*std::numbers::pi/(2*(n+1)));
  const double critical=2/omega;
  std::ofstream out("verlet_stability.csv");
  out << "step,h,amplitude\n" << std::setprecision(16);
  for(double factor:{.99,1.01}) {
    Vector<> x(n),v(n);v=0.;
    for(int j=0;j<n;j++) x(j)=j+1+1e-8*std::sin((j+1)*n*std::numbers::pi/(n+1));
    double amp=0; const int steps=40;
    const double h = factor * critical;
    int step = 0;
    SolveODE_Verlet(steps*factor*critical,steps,x,v,std::make_shared<MSS_Function<1>>(system),
      [&](double, VectorView<> state) {
        double displacement = 0;
        for (int j = 0; j < n; ++j)
          displacement = std::max(displacement, std::abs(state(j) - j - 1));
        amp = std::max(amp, displacement);
        out << ++step << ',' << h << ',' << displacement << '\n';
      });
    std::cout<<"Verlet critical "<<critical<<" h "<<critical*factor<<" max displacement "<<amp<<'\n';
  }
}
