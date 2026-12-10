#include <iostream>
#include <iomanip>
#include <cmath>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <adaptive.hpp>

using namespace ASC_ode;


// y' = -y^2, y(0) = 1, exact solution y(t) = 1/(1+t).
class Riccati : public NonlinearFunction
{
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override { f(0) = -x(0)*x(0); }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override { df(0,0) = -2*x(0); }
};


// Test of the step-size control when Newton's method does not converge (exercise of section 20:
// "handling of non-converging Newton iterations"):
//   test_newton_fail tau0 tol
// implicit Euler (order 1, estimate) and Crank-Nicolson (order 2, we continue with it), first step tau0, up to t = 10.
// prints  accepted  rejected  newtonFailed  y(10)  error
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(10);
  double tau0 = (argc > 1) ? std::stod(argv[1]) : 100.0;
  double tol = (argc > 2) ? std::stod(argv[2]) : 0.05;
  auto rhs = std::make_shared<Riccati>();
  auto low = std::make_shared<ImplicitEuler>(rhs);
  auto high = std::make_shared<CrankNicolson>(rhs);
  EmbeddedPair stepper(rhs, low, high, 1);
  Vector<> y = { 1.0 };
  AdaptiveStatistics stat = SolveODE_Adaptive(stepper, 10.0, tau0, tol, y);
  std::cout << stat.accepted << " " << stat.rejected << " " << stat.newtonFailed << " " << y(0) << " " << std::abs(y(0) - 1.0/11.0) << std::endl;
}
