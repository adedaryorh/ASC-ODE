#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <stdexcept>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <explicitRK.hpp>
#include <adaptive.hpp>

using namespace ASC_ode;


// Arenstorf orbit (section 20): satellite in the earth-moon system in the co-rotating frame.
// State y = (x1, x2, x1', x2'), the equations are those of the lecture:
//   x1'' = x1 + 2 x2' - muh (x1 + mu) / N1 - mu (x1 - muh) / N2
//   x2'' = x2 - 2 x1' - muh x2 / N1       - mu x2 / N2
//   N1 = ((x1 + mu)^2 + x2^2)^(3/2),  N2 = ((x1 - muh)^2 + x2^2)^(3/2),  mu = 0.012277471, muh = 1 - mu
// Only explicit methods are used here, so the derivative is not needed.
class Arenstorf : public NonlinearFunction
{
  double mu = 0.012277471;
  double muh = 1 - 0.012277471;
public:
  size_t dimX() const override { return 4; }
  size_t dimF() const override { return 4; }

  void evaluate (VectorView<double> y, VectorView<double> f) const override
  {
    double x1 = y(0), x2 = y(1), v1 = y(2), v2 = y(3);
    double N1 = std::pow((x1 + mu)*(x1 + mu) + x2*x2, 1.5);
    double N2 = std::pow((x1 - muh)*(x1 - muh) + x2*x2, 1.5);
    f(0) = v1;
    f(1) = v2;
    f(2) = x1 + 2*v2 - muh*(x1 + mu)/N1 - mu*(x1 - muh)/N2;
    f(3) = x2 - 2*v1 - muh*x2/N1 - mu*x2/N2;
  }

  void evaluateDeriv (VectorView<double>, MatrixView<double>) const override
  {
    throw std::runtime_error("Arenstorf: the derivative is only needed by implicit methods");
  }
};


const double T = 17.0652166;           // period of the orbit (lecture)
const double kmPerUnit = 384000;       // unit of length: mean earth-moon distance

Vector<> startValue () { return Vector<>{ 0.994, 0, 0, -2.0015851063790825 }; }

// distance of the position x(T) from the start position x(0) in km (the orbit is periodic)
double errorKm (const Vector<> & y)
{
  return kmPerUnit * std::hypot(y(0) - 0.994, y(1));
}


// three uses:
//   test_arenstorf adapt tol      Bogacki-Shampine with step-size control: prints  error [km]  accepted  rejected
//   test_arenstorf orbit tol      prints  t  x1  x2  tau  for every accepted step
//   test_arenstorf rk4 steps      classical RK4 with constant step T/steps: prints  error [km]
//   test_arenstorf rk4path steps  like rk4, but prints  t  x1  x2  for every step (our own addition: bad mission)
// Every mode takes an optional last argument dv (our own addition): it is added to the start velocity x2(0).
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);
  std::string mode = (argc > 1) ? argv[1] : "adapt";
  auto rhs = std::make_shared<Arenstorf>();
  Vector<> y = startValue();
  if (argc > 3) y(3) += std::stod(argv[3]);

  if (mode == "rk4path")
  {
    int steps = std::stoi(argv[2]);
    ExplicitRungeKutta stepper(rhs, RK4a, RK4b, RK4c);
    std::cout << 0.0 << " " << y(0) << " " << y(1) << std::endl;
    for (int i = 0; i < steps; i++)
    {
      stepper.doStep(T/steps, y);
      std::cout << (i+1)*T/steps << " " << y(0) << " " << y(1) << std::endl;
    }
    return 0;
  }

  if (mode == "rk4")
  {
    int steps = (argc > 2) ? std::stoi(argv[2]) : 1000;
    ExplicitRungeKutta stepper(rhs, RK4a, RK4b, RK4c);
    for (int i = 0; i < steps; i++)
      stepper.doStep(T/steps, y);
    std::cout << errorKm(y) << std::endl;
    return 0;
  }

  double tol = (argc > 2) ? std::stod(argv[2]) : 1e-6;
  EmbeddedExplicitRungeKutta stepper(rhs, BSa, BSb, BSbhat, BSc, 2);
  if (mode == "orbit")
  {
    double told = 0;
    std::cout << 0.0 << " " << y(0) << " " << y(1) << " " << 0.0 << std::endl;
    SolveODE_Adaptive(stepper, T, 0.01, tol, y,
                      [&](double t, VectorView<double> yy)
                      { std::cout << t << " " << yy(0) << " " << yy(1) << " " << t - told << std::endl; told = t; });
  }
  else
  {
    auto stat = SolveODE_Adaptive(stepper, T, 0.01, tol, y);
    std::cout << errorKm(y) << " " << stat.accepted << " " << stat.rejected << std::endl;
  }
}
