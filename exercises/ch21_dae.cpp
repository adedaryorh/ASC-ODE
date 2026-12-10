#include "constrained_run.hpp"

int main() {
  for(double rho : {1.,.8}) {
    MassSpringSystem<2> m; m.setGravity({0,-1});
    auto anchor=m.addFix({{0,0}});
    auto bob=m.addMass({1,{.6,-.8}});
    m.addConstraint({1,{anchor,bob}});
    constrainedRun(m,rho==1?"dae_1":"dae_08",rho,10,1000);
  }
}
