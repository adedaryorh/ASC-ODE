#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <explicitRK.hpp>
#include <adaptive.hpp>

using namespace ASC_ode;


// harmonic oscillator y'' = -y as a first-order system, exact solution (cos t, -sin t) for y(0) = (1, 0)
class Oscillator : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override { f(0) = x(1); f(1) = -x(0); }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  { df = 0.0; df(0,1) = 1; df(1,0) = -1; }
};


// Step-size control with the Bogacki-Shampine pair on the oscillator up to t = tend (default 2 pi):
//   test_adaptive tol [tend]        prints  error at tend   accepted steps   rejected steps
//   test_adaptive steps tol tend    prints  t  tau  for every accepted step (the step-size history)
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);
  auto rhs = std::make_shared<Oscillator>();
  EmbeddedExplicitRungeKutta stepper(rhs, BSa, BSb, BSbhat, BSc, 2);
  Vector<> y = { 1, 0 };

  if (argc > 1 && std::string(argv[1]) == "steps")
  {
    double tol = std::stod(argv[2]);
    double tend = std::stod(argv[3]);
    double told = 0;
    SolveODE_Adaptive(stepper, tend, 0.1, tol, y,
                      [&](double t, VectorView<double> yy) { std::cout << t << " " << t - told << std::endl; told = t; });
    return 0;
  }

  double tol = (argc > 1) ? std::stod(argv[1]) : 1e-6;
  double tend = (argc > 2) ? std::stod(argv[2]) : 2*std::numbers::pi;
  auto stat = SolveODE_Adaptive(stepper, tend, 0.1, tol, y);
  std::cout << std::hypot(y(0) - std::cos(tend), y(1) + std::sin(tend)) << " "
            << stat.accepted << " " << stat.rejected << std::endl;
}
