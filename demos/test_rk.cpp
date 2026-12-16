#include <iostream>
#include <iomanip>
#include <string>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// harmonic oscillator y'' = -y as a first-order system (as in test_ode)
class MassSpring : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -x(0);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -1;
  }
};


// Butcher tableau of an s-stage method: name is "GL<s>" (Gauss-Legendre) or "RA<s>" (Radau IIA),
// the points c come from the lecturer's GaussLegendre / GaussRadau, a and b from computeABfromC.
std::tuple<Matrix<>, Vector<>, Vector<>> tableau (const std::string & name)
{
  int stages = std::stoi(name.substr(2));
  Vector<> c(stages), w(stages);
  if (name.substr(0, 2) == "GL")
    GaussLegendre(c, w);
  else if (name.substr(0, 2) == "RA")
    GaussRadau(c, w);
  else
    throw std::invalid_argument("method must be GL<s> or RA<s>");
  auto [a, b] = computeABfromC(c);
  return { a, b, c };
}


// two uses:
//   test_rk tab METHOD            prints the Butcher tableau: c, then a (one row per line), then b
//   test_rk steps tend METHOD     solves y'' = -y, y(0) = (1,0) with that method and prints the final y
//                                 (default 100 steps, tend 2 pi, GL3)
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);

  if (argc > 2 && std::string(argv[1]) == "tab")
  {
    auto [a, b, c] = tableau(argv[2]);
    int s = c.size();
    for (int j = 0; j < s; j++) std::cout << c(j) << " ";
    std::cout << std::endl;
    for (int j = 0; j < s; j++)
    {
      for (int l = 0; l < s; l++) std::cout << a(j,l) << " ";
      std::cout << std::endl;
    }
    for (int j = 0; j < s; j++) std::cout << b(j) << " ";
    std::cout << std::endl;
    return 0;
  }

  int steps = (argc > 1) ? std::stoi(argv[1]) : 100;
  double tend = (argc > 2) ? std::stod(argv[2]) : 2*std::numbers::pi;
  std::string method = (argc > 3) ? argv[3] : "GL3";
  double tau = tend/steps;

  Vector<> y = { 1, 0 };
  auto rhs = std::make_shared<MassSpring>();
  auto [a, b, c] = tableau(method);
  ImplicitRungeKutta stepper(rhs, a, b, c);

  for (int i = 0; i < steps; i++)
    stepper.doStep(tau, y);
  std::cout << y(0) << " " << y(1) << std::endl;
}
