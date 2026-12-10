#include "functions.hpp"
#include <iomanip>
using namespace ASC_ode;

int main() {
  constexpr double gravityOverLength = 9.81;
  PendulumAD pendulum(gravityOverLength);
  Matrix<> jacobian(2, 2);
  std::cout << "angle,ad,exact\n" << std::setprecision(16);
  for (int i = 0; i <= 200; ++i) {
    const double angle = std::numbers::pi * (i - 100) / 100;
    Vector<> state = {angle, 0.3};
    pendulum.evaluateDeriv(state, jacobian);
    const double exact = -gravityOverLength * std::cos(angle);
    if (std::abs(jacobian(1, 0) - exact) > 1e-12 ||
        jacobian(0, 0) != 0 || jacobian(0, 1) != 1 || jacobian(1, 1) != 0)
      throw std::runtime_error("Pendulum Jacobian mismatch");
    std::cout << angle << ',' << jacobian(1, 0) << ',' << exact << '\n';
  }
}
