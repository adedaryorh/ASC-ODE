#include "spring_trace.hpp"
using namespace ASC_ode;

int main() {
  auto spring = std::make_shared<UnitSpring>();
  ExplicitEuler forward(spring);
  ImplicitEuler implicit(spring);
  ImprovedEuler midpoint(spring);
  CrankNicolson cn(spring);
  for (int steps : {16, 32, 128}) {
    const std::string suffix = "_phase_" + std::to_string(steps) + ".csv";
    springTrace(forward, "explicit" + suffix, steps);
    springTrace(implicit, "implicit" + suffix, steps);
    springTrace(midpoint, "midpoint" + suffix, steps);
    springTrace(cn, "cn" + suffix, steps);
  }
  for (int steps : {32, 128}) {
    const std::string suffix = "_long_" + std::to_string(steps) + ".csv";
    springTrace(forward, "explicit" + suffix, steps, 20);
    springTrace(implicit, "implicit" + suffix, steps, 20);
    springTrace(midpoint, "midpoint" + suffix, steps, 20);
    springTrace(cn, "cn" + suffix, steps, 20);
  }
}
