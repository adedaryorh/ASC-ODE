#include "constrained_run.hpp"

int main() {
  for(int links : {2,4}) {
    MassSpringSystem<2> m; m.setGravity({0,-1});
    auto last=m.addFix({{0,0}});
    for(int i=1;i<=links;i++) {
      auto bob=m.addMass({1,{.6*i,-.8*i}});
      m.addConstraint({1,{last,bob}}); last=bob;
    }
    constrainedRun(m,"chain"+std::to_string(links),.8,4,800);
  }
  MassSpringSystem<2> crane; auto left=crane.addFix({{0,0}});
  auto right=crane.addFix({{1,0}}); auto apex=crane.addMass({1,{.5,1}});
  auto tip=crane.addMass({1,{1.5,1},{0,.2}});
  for(auto base:{left,right}) crane.addSpring({std::sqrt(1.25),100,{base,apex}});
  crane.addSpring({1,100,{apex,tip}}); crane.addSpring({std::sqrt(1.25),100,{right,tip}});
  constrainedRun(crane,"crane",.8,6,600);
  MassSpringSystem<3> top; top.setGravity({0,0,-1}); auto pivot=top.addFix({{0,0,0}});
  std::array<Connector,3> ring;
  for(int i=0;i<3;i++) {
    const double phi=2*std::numbers::pi*i/3;
    // Tilt the symmetry axis by 0.2 radians. Rotate positions and velocities together.
    double X=std::cos(phi),Y=std::sin(phi),c=std::cos(.2),s=std::sin(.2);
    ring[i]=top.addMass({1,{c*X+s,Y,c-s*X},{-8*c*Y,8*X,8*s*Y}});
    top.addConstraint({std::sqrt(2.),{pivot,ring[i]}});
  }
  for(int i=0;i<3;i++) top.addConstraint({std::sqrt(3.),{ring[i],ring[(i+1)%3]}});
  constrainedRun(top,"top",.8,1,500);
}
