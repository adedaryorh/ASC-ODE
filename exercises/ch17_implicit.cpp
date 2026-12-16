#include "spring_trace.hpp"
using namespace ASC_ode;

int main() {
  auto spring = std::make_shared<UnitSpring>();
  ImplicitEuler method_implicit(spring);
  CrankNicolson method_cn(spring);
  for (int steps : {16, 64, 128}) {
    springTrace(method_implicit, "implicit_spring_" + std::to_string(steps) + ".csv", steps);
    springTrace(method_cn, "cn_spring_" + std::to_string(steps) + ".csv", steps);
  }
}
