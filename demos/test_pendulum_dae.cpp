#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include <nonlinfunc.hpp>
#include "../mechsystem/Newmark.hpp"

using namespace ASC_ode;


// Pendulum as a DAE (section 21, "Systems with constraints"): mass m = 1 at x = (x, z), anchor in the origin,
// stick of length l, gravity -g e_z. State y = (x, z, lambda). Right-hand side:
//     (x'', z'') = (0, -g) + lambda * grad c(x) = (0, -g) + 2 lambda (x, z)      (rows 0, 1)
//     c(x) = x^2 + z^2 - l^2                                                    (row 2: the constraint)
// The mass function is the Projector (1, 1, 0): the row of lambda has no "acceleration".
class PendulumDAE : public NonlinearFunction
{
  double m_length, m_gravity;
public:
  PendulumDAE(double length, double gravity = 9.81) : m_length(length), m_gravity(gravity) {}
  size_t dimX() const override { return 3; }
  size_t dimF() const override { return 3; }

  void evaluate (VectorView<double> y, VectorView<double> f) const override
  {
    f(0) = 2*y(2)*y(0);
    f(1) = -m_gravity + 2*y(2)*y(1);
    f(2) = y(0)*y(0) + y(1)*y(1) - m_length*m_length;
  }

  void evaluateDeriv (VectorView<double> y, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,0) = 2*y(2);  df(0,2) = 2*y(0);
    df(1,1) = 2*y(2);  df(1,2) = 2*y(1);
    df(2,0) = 2*y(0);  df(2,1) = 2*y(1);
  }
};


// Pendulum of length 1 from the angle alpha0 (from the downward vertical), at rest, up to tend:
//   test_pendulum_dae steps tend alpha0 rho_inf
// prints  t  x  z  lambda  c(x)   (also for t = 0)
// Consistent start: c(x0) = 0, velocity 0 (tangential), and the true acceleration:
//   c'' = 2 (|v|^2 + x.a) = 0 and v = 0 give  x.a = 0, i.e. lambda_0 = g z_0 / (2 l^2).
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 100;
  double tend = (argc > 2) ? std::stod(argv[2]) : 10.0;
  double alpha0 = (argc > 3) ? std::stod(argv[3]) : 1.0;
  double rho = (argc > 4) ? std::stod(argv[4]) : 1.0;
  double l = 1.0, g = 9.81;
  std::cout << std::setprecision(15);

  double x0 = l*std::sin(alpha0), z0 = -l*std::cos(alpha0);
  double lambda0 = g*z0/(2*l*l);
  Vector<> y = { x0, z0, lambda0 };
  Vector<> dy = { 0, 0, 0 };
  Vector<> ddy = { 2*lambda0*x0, -g + 2*lambda0*z0, 0 };

  auto rhs = std::make_shared<PendulumDAE>(l, g);
  auto mass = std::make_shared<Projector>(3, 0, 2);

  auto print = [&](double t, VectorView<double> s)
  {
    std::cout << t << " " << s(0) << " " << s(1) << " " << s(2) << " " << s(0)*s(0)+s(1)*s(1)-l*l << std::endl;
  };
  print(0.0, y);
  SolveODE_Alpha(tend, steps, rho, y, dy, ddy, rhs, mass, print);
}
