#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>
#include <adaptive.hpp>

using namespace ASC_ode;


// RC circuit in autonomous form, y = (U, t), as in test_rc (section 17): U' = (cos(100 pi t) - U) / (R C), t' = 1
// For R = 100, C = 1e-6 it is stiff (lambda = -1e4).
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


// Step-size control on the stiff RC circuit up to t = 0.1, tolerance tol:
//   test_pair explicit tol     Bogacki-Shampine (explicit pair of 20.1)
//   test_pair ie_ra2 tol       implicit pair: implicit Euler (order 1, estimate) and two-stage Radau IIA (order 3)
//   test_pair ra2_ra3 tol      implicit pair: two-stage Radau IIA (order 3, estimate) and three-stage Radau IIA (order 5)
// prints  accepted  rejected  U(0.1)
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);
  std::string kind = (argc > 1) ? argv[1] : "ie_ra2";
  double tol = (argc > 2) ? std::stod(argv[2]) : 1e-4;
  auto rhs = std::make_shared<RCCircuit>(100.0, 1e-6);
  Vector<> y = { 0, 0 };
  AdaptiveStatistics stat;
  double tlast = 0;
  auto remember = [&](double t, VectorView<double>) { tlast = t; };

  try
  {
  if (kind == "explicit")
  {
    EmbeddedExplicitRungeKutta stepper(rhs, BSa, BSb, BSbhat, BSc, 2);
    stat = SolveODE_Adaptive(stepper, 0.1, 1e-4, tol, y, remember);
  }
  else
  {
    // implicit pairs of two TimeSteppers; "ie_ra2": implicit Euler (p = 1) and 2-stage Radau IIA (order 3),
    // "ra2_ra3": 2-stage Radau IIA (p = 3) and 3-stage Radau IIA (order 5)
    auto radau = [&](int stages)
    {
      Vector<> c(stages), w(stages);
      GaussRadau(c, w);
      auto [a, b] = computeABfromC(c);
      return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
    };
    std::shared_ptr<TimeStepper> low, high;
    int p;
    if (kind == "ie_ra2") { low = std::make_shared<ImplicitEuler>(rhs); high = radau(2); p = 1; }
    else                  { low = radau(2); high = radau(3); p = 3; }
    EmbeddedPair stepper(rhs, low, high, p);
    stat = SolveODE_Adaptive(stepper, 0.1, 1e-4, tol, y, remember);
  }
  }
  catch (std::exception & e)
  {
    std::cout << "failed at t = " << tlast << ": " << e.what() << std::endl;
    return 1;
  }
  std::cout << stat.accepted << " " << stat.rejected << " " << y(0) << std::endl;
}
