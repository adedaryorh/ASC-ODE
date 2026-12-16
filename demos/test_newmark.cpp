#include <iostream>
#include <iomanip>
#include <string>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include "../mechsystem/Newmark.hpp"

using namespace ASC_ode;


// harmonic oscillator  x'' = -x  as  M x'' = F(x)  with  M = identity and F(x) = -x
class OscillatorForce : public NonlinearFunction
{
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override { f(0) = -x(0); }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override { df(0,0) = -1; }
};


// The lecturer's SolveODE_Newmark (mechsystem/Newmark.hpp, beta = 1/4, gamma = 1/2) on x'' = -x,
// x(0) = 1, x'(0) = 0, up to t = tend with the given number of steps.
//   test_newmark steps tend        prints the final  x  and  v = x'
// (exact: x = cos(tend), v = -sin(tend))
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 100;
  double tend = (argc > 2) ? std::stod(argv[2]) : 2*std::numbers::pi;
  std::cout << std::setprecision(17);

  Vector<> x = { 1 };
  Vector<> dx = { 0 };
  auto rhs = std::make_shared<OscillatorForce>();
  auto mass = std::make_shared<IdentityFunction>(1);

  SolveODE_Newmark(tend, steps, x, dx, rhs, mass);
  std::cout << x(0) << " " << dx(0) << std::endl;
}
