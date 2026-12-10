#include "spring_trace.hpp"
using namespace ASC_ode;

int main() {
  auto spring = std::make_shared<UnitSpring>();
  ExplicitEuler method_explicit(spring);
  ImprovedEuler method_midpoint(spring);
  for (int steps : {16, 64}) {
    springTrace(method_explicit, "explicit_spring_" + std::to_string(steps) + ".csv", steps);
    springTrace(method_midpoint, "midpoint_spring_" + std::to_string(steps) + ".csv", steps);
  }
}
