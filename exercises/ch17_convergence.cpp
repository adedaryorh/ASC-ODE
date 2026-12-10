#include "models.hpp"
#include <iomanip>
using namespace ASC_ode;

void measure(const char* name, TimeStepper& method) {
  const double period = 2 * std::numbers::pi;
  for (int steps = 16; steps <= 4096; steps *= 2) {
    const double h = period / steps;
    Vector<> y = {1, 0};
    for (int i = 0; i < steps; ++i) method.doStep(h, y);
    std::cout << name << ',' << steps << ',' << h << ','
              << std::hypot(y(0) - 1, y(1)) << '\n';
  }
}

int main() {
  auto spring = std::make_shared<UnitSpring>();
  ExplicitEuler forward(spring);
  ImplicitEuler implicit(spring);
  ImprovedEuler midpoint(spring);
  CrankNicolson cn(spring);

  std::cout << "method,N,h,error\n" << std::setprecision(16);
  measure("explicit", forward);
  measure("implicit", implicit);
  measure("midpoint", midpoint);
  measure("cn", cn);
}
