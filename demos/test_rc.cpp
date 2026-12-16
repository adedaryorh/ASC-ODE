#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;


// RC circuit in autonomous form (exercise of section 17).
// Capacitor voltage U with  U' = (U0 cos(omega t) - U) / (R C).
// Time is an extra unknown, y = (U, t) with t' = 1, so that the right-hand side
// does not depend on t explicitly:
//    y0' = (U0 cos(omega y1) - y0) / (R C)
//    y1' = 1
class RCCircuit : public NonlinearFunction
{
private:
  double R, C, U0, omega;

public:
  RCCircuit(double R_, double C_, double U0_ = 1.0, double omega_ = 100*std::numbers::pi)
    : R(R_), C(C_), U0(U0_), omega(omega_) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = (U0*std::cos(omega*x(1)) - x(0)) / (R*C);
    f(1) = 1;
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,0) = -1.0 / (R*C);
    df(0,1) = -U0*omega*std::sin(omega*x(1)) / (R*C);
    // second row: f1 = 1 is constant, its derivative is zero
  }
};


// command line:  test_rc [steps] [tend] [method] [R] [C]
//   method: EE, IM, IE or CN;  defaults: 100 steps, tend = 0.1, CN, R = 100, C = 1e-6
// prints  t  U(t)  for t = 0, tau, 2 tau, ... with the start U(0) = 0
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 100;
  double tend = (argc > 2) ? std::stod(argv[2]) : 0.1;
  std::string method = (argc > 3) ? argv[3] : "CN";
  double R = (argc > 4) ? std::stod(argv[4]) : 100.0;
  double C = (argc > 5) ? std::stod(argv[5]) : 1e-6;
  double tau = tend/steps;
  std::cout << std::setprecision(15);

  Vector<> y = { 0, 0 };   // U(0) = 0, t = 0
  auto rhs = std::make_shared<RCCircuit>(R, C);

  std::shared_ptr<TimeStepper> stepper;
  if (method == "EE")
    stepper = std::make_shared<ExplicitEuler>(rhs);
  else if (method == "IM")
    stepper = std::make_shared<ImprovedEuler>(rhs);
  else if (method == "IE")
    stepper = std::make_shared<ImplicitEuler>(rhs);
  else
    stepper = std::make_shared<CrankNicolson>(rhs);

  std::cout << y(1) << "  " << y(0) << std::endl;
  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);
    std::cout << y(1) << "  " << y(0) << std::endl;
  }
}
