#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <autodiff.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>
#include <adaptive.hpp>

using namespace ASC_ode;


// Oregonator (Belousov-Zhabotinsky reaction), section 20: five concentrations c1 ... c5,
//   c1' = -k1 c1 c2 - k3 c1 c3 + k4 c3^2
//   c2' = -k1 c1 c2 - k2 c2 c3 + k5 c5
//   c3' =  k1 c1 c2 - k2 c2 c3 + k3 c1 c3 - 2 k4 c3^2
//   c4' =  k1 c1 c2 + 2 k2 c2 c3 + k4 c3^2
//   c5' =  k3 c1 c3 - k5 c5
// with k1 = 1.34, k2 = 1.6e9, k3 = 8.0e3, k4 = 4.0e7, k5 = 1. The system is stiff (eigenvalues down to -4e5).
// The right-hand side is written once as a template: double gives f, AutoDiff<5> gives the Jacobian
// (as for the pendulum in section 18).
class Oregonator : public NonlinearFunction
{
  double k1 = 1.34, k2 = 1.6e9, k3 = 8.0e3, k4 = 4.0e7, k5 = 1.0;
public:
  size_t dimX() const override { return 5; }
  size_t dimF() const override { return 5; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<5>> x_ad(5), f_ad(5);
    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    x_ad(2) = Variable<2>(x(2));
    x_ad(3) = Variable<3>(x(3));
    x_ad(4) = Variable<4>(x(4));
    T_evaluate<AutoDiff<5>>(x_ad, f_ad);
    for (size_t i = 0; i < 5; i++)
      for (size_t j = 0; j < 5; j++)
        df(i,j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate (VectorView<T> c, VectorView<T> f) const
  {
    T r1 = k1 * c(0) * c(1);
    T r2 = k2 * c(1) * c(2);
    T r3 = k3 * c(0) * c(2);
    T r4 = k4 * c(2) * c(2);
    T r5 = k5 * c(4);
    f(0) = r4 - r1 - r3;
    f(1) = r5 - r1 - r2;
    f(2) = r1 - r2 + r3 - 2.0 * r4;
    f(3) = r1 + 2.0 * r2 + r4;
    f(4) = r3 - r5;
  }
};


// Oregonator on [0, tend] with step-size control and the scaled error norm (atol = 1e-12, rtol, tol = 1):
//   test_oregonator METHOD rtol [tend [atol]]        METHOD: bs (explicit Bogacki-Shampine), ie_ra2 (implicit Euler + Radau IIA 2),
//                                             ra2_ra3 (Radau IIA 2 + 3)
//        prints  accepted  rejected  newton_failed  c1 ... c5 at tend
//   test_oregonator traj METHOD rtol [tend]   prints  t  c1 ... c5  tau  for every accepted step
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(10);
  int arg = 1;
  bool traj = (argc > 1 && std::string(argv[1]) == "traj");
  if (traj) arg++;
  std::string method = (argc > arg) ? argv[arg] : "ra2_ra3";
  double rtol = (argc > arg+1) ? std::stod(argv[arg+1]) : 1e-6;
  double tend = (argc > arg+2) ? std::stod(argv[arg+2]) : 300.0;
  double atol = (argc > arg+3) ? std::stod(argv[arg+3]) : 1e-12;

  auto rhs = std::make_shared<Oregonator>();
  Vector<> y = { 0.05, 1e-4, 1e-10, 0.1, 1e-4 };

  auto radau = [&](int stages)
  {
    Vector<> c(stages), w(stages);
    GaussRadau(c, w);
    auto [a, b] = computeABfromC(c);
    return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
  };

  std::shared_ptr<EmbeddedTimeStepper> stepper;
  if (method == "bs")
  {
    auto s = std::make_shared<EmbeddedExplicitRungeKutta>(rhs, BSa, BSb, BSbhat, BSc, 2);
    s->setScaledNorm(atol, rtol);
    stepper = s;
  }
  else
  {
    std::shared_ptr<TimeStepper> low, high;
    int p;
    if (method == "ie_ra2") { low = std::make_shared<ImplicitEuler>(rhs); high = radau(2); p = 1; }
    else                    { low = radau(2); high = radau(3); p = 3; }
    auto s = std::make_shared<EmbeddedPair>(rhs, low, high, p);
    s->setScaledNorm(atol, rtol);
    stepper = s;
  }

  double told = 0;
  AdaptiveStatistics stat;
  try
  {
    auto callback = [&](double t, VectorView<double> yy)
    {
      if (traj)
      {
        std::cout << t;
        for (int k = 0; k < 5; k++) std::cout << " " << yy(k);
        std::cout << " " << t - told << std::endl;
      }
      told = t;
    };
    stat = SolveODE_Adaptive(*stepper, tend, 1e-6, 1.0, y, callback);
  }
  catch (std::exception & e)
  {
    std::cout << "failed at t = " << told << ": " << e.what() << std::endl;
    return 1;
  }
  if (!traj)
  {
    std::cout << stat.accepted << " " << stat.rejected << " " << stat.newtonFailed;
    for (int k = 0; k < 5; k++) std::cout << " " << y(k);
    std::cout << std::endl;
  }
}
