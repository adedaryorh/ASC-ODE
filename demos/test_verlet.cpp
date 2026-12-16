#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <autodiff.hpp>
#include <verlet.hpp>

using namespace ASC_ode;


// The pendulum  alpha'' = -(g/l) sin(alpha)  as a first-order system  y = (alpha, alpha')  (as in test_pendulum, 18.5):
// the right-hand side is written once as a template, AutoDiff<2> gives the Jacobian for the implicit methods.
class Pendulum : public NonlinearFunction
{
  double m_length, m_gravity, m_friction;     // m_friction: our own addition (21.2 with friction), 0 = the lecture pendulum
public:
  Pendulum(double length, double gravity = 9.81, double friction = 0) : m_length(length), m_gravity(gravity), m_friction(friction) {}
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override { T_evaluate<double>(x, f); }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<2>> x_ad(2), f_ad(2);
    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    T_evaluate<AutoDiff<2>>(x_ad, f_ad);
    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 2; j++)
        df(i,j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate (VectorView<T> x, VectorView<T> f) const
  {
    f(0) = x(1);
    f(1) = -m_gravity/m_length*sin(x(0)) - m_friction*x(1);
  }
};


// Long-time simulation of the pendulum (l = 1) from y = (alpha0, 0), printed every `every` steps:
//   test_verlet steps tend alpha0 METHOD [every [friction]]   METHOD: EE, IE, CN, SV (Stormer-Verlet)
//   friction c (our own addition, default 0) adds the term -c*alpha' to the acceleration (damped pendulum)
// prints  t  alpha  alpha'   (default: every step)
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 10000;
  double tend = (argc > 2) ? std::stod(argv[2]) : 100.0;
  double alpha0 = (argc > 3) ? std::stod(argv[3]) : 1.0;
  std::string method = (argc > 4) ? argv[4] : "SV";
  int every = (argc > 5) ? std::stoi(argv[5]) : 1;
  double friction = (argc > 6) ? std::stod(argv[6]) : 0.0;
  double tau = tend / steps;
  std::cout << std::setprecision(17);

  auto rhs = std::make_shared<Pendulum>(1.0, 9.81, friction);
  std::shared_ptr<TimeStepper> stepper;
  if (method == "EE")      stepper = std::make_shared<ExplicitEuler>(rhs);
  else if (method == "IE") stepper = std::make_shared<ImplicitEuler>(rhs);
  else if (method == "CN") stepper = std::make_shared<CrankNicolson>(rhs);
  else                     stepper = std::make_shared<StormerVerlet>(rhs);

  Vector<> y = { alpha0, 0.0 };
  std::cout << 0.0 << " " << y(0) << " " << y(1) << std::endl;
  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);
    if ((i+1) % every == 0)
      std::cout << (i+1) * tau << " " << y(0) << " " << y(1) << std::endl;
  }
}
