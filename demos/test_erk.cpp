#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>

using namespace ASC_ode;


// harmonic oscillator y'' = -y as a first-order system
class Oscillator : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override { f(0) = x(1); f(1) = -x(0); }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  { df = 0.0; df(0,1) = 1; df(1,0) = -1; }
};

// RC circuit in autonomous form, y = (U, t), as in test_rc (section 17): U' = (cos(100 pi t) - U) / (R C), t' = 1
class RCCircuit : public NonlinearFunction
{
  double R, C;
public:
  RCCircuit(double R_, double C_) : R(R_), C(C_) {}
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  { f(0) = (std::cos(100*std::numbers::pi*x(1)) - x(0)) / (R*C); f(1) = 1; }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,0) = -1.0 / (R*C);
    df(0,1) = -100*std::numbers::pi*std::sin(100*std::numbers::pi*x(1)) / (R*C);
  }
};


// method names: EE (explicit Euler), RK2 (explicit mid-point), RK4 (classical Runge-Kutta),
// GL<s> and RA<s> (implicit, from section 19.1)
std::shared_ptr<TimeStepper> makeStepper (const std::string & name, std::shared_ptr<NonlinearFunction> rhs)
{
  if (name == "EE")  return std::make_shared<ExplicitEuler>(rhs);
  if (name == "RK2") return std::make_shared<ExplicitRungeKutta>(rhs, RK2a, RK2b, RK2c);
  if (name == "RK4") return std::make_shared<ExplicitRungeKutta>(rhs, RK4a, RK4b, RK4c);
  int stages = std::stoi(name.substr(2));
  Vector<> c(stages), w(stages);
  if (name.substr(0, 2) == "GL") GaussLegendre(c, w);
  else if (name.substr(0, 2) == "RA") GaussRadau(c, w);
  else throw std::invalid_argument("unknown method " + name);
  auto [a, b] = computeABfromC(c);
  return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
}


// two problems:
//   test_erk osc steps METHOD           y'' = -y, y(0) = (1,0), up to t = 2 pi; prints the final y   (exact: 1 0)
//   test_erk rc steps METHOD [R] [C]    RC circuit, U(0) = 0, up to t = 0.1; prints  max |U|  and the final U
//                                       (defaults R = 100, C = 1e-6, i.e. lambda = -1e4)
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);
  std::string problem = (argc > 1) ? argv[1] : "osc";
  int steps = (argc > 2) ? std::stoi(argv[2]) : 100;
  std::string method = (argc > 3) ? argv[3] : "RK4";

  if (problem == "osc")
  {
    double tau = 2*std::numbers::pi/steps;
    Vector<> y = { 1, 0 };
    auto stepper = makeStepper(method, std::make_shared<Oscillator>());
    for (int i = 0; i < steps; i++)
      stepper->doStep(tau, y);
    std::cout << y(0) << " " << y(1) << std::endl;
  }
  else
  {
    double R = (argc > 4) ? std::stod(argv[4]) : 100.0;
    double C = (argc > 5) ? std::stod(argv[5]) : 1e-6;
    double tau = 0.1/steps;
    Vector<> y = { 0, 0 };
    auto stepper = makeStepper(method, std::make_shared<RCCircuit>(R, C));
    double umax = 0;
    for (int i = 0; i < steps; i++)
    {
      stepper->doStep(tau, y);
      umax = std::max(umax, std::abs(y(0)));
    }
    std::cout << umax << " " << y(0) << std::endl;
  }
}
