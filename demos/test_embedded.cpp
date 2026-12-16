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


// Bogacki-Shampine pair on the oscillator (section 20, exercise: embedded Runge-Kutta)
//   test_embedded orders steps    final error at t = 2 pi with constant steps, printed as
//                                 "error of b (order 3)   error of bhat (order 2)"
//                                 (b and bhat are used one after the other in our ExplicitRungeKutta)
//   test_embedded est tau         one step of size tau from y = (1,0), printed as
//                                 "errest   error of y_{n+1}   error of yhat_{n+1}"
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);
  std::string mode = (argc > 1) ? argv[1] : "orders";
  auto rhs = std::make_shared<Oscillator>();

  if (mode == "orders")
  {
    int steps = (argc > 2) ? std::stoi(argv[2]) : 40;
    double tau = 2*std::numbers::pi/steps;
    ExplicitRungeKutta withB(rhs, BSa, BSb, BSc), withBhat(rhs, BSa, BSbhat, BSc);
    Vector<> y1 = { 1, 0 }, y2 = { 1, 0 };
    for (int i = 0; i < steps; i++)
    {
      withB.doStep(tau, y1);
      withBhat.doStep(tau, y2);
    }
    std::cout << std::hypot(y1(0)-1, y1(1)) << " " << std::hypot(y2(0)-1, y2(1)) << std::endl;
  }
  else
  {
    double tau = (argc > 2) ? std::stod(argv[2]) : 0.1;
    EmbeddedExplicitRungeKutta bs(rhs, BSa, BSb, BSbhat, BSc, 2);
    Vector<> y = { 1, 0 };
    double errest = bs.doStepWithError(tau, y);
    ExplicitRungeKutta withBhat(rhs, BSa, BSbhat, BSc);
    Vector<> yhat = { 1, 0 };
    withBhat.doStep(tau, yhat);
    std::cout << errest << " "
              << std::hypot(y(0) - std::cos(tau), y(1) + std::sin(tau)) << " "
              << std::hypot(yhat(0) - std::cos(tau), yhat(1) + std::sin(tau)) << std::endl;
  }
}
