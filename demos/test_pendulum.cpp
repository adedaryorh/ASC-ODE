#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <autodiff.hpp>

using namespace ASC_ode;


// The pendulum  alpha'' = -(g/l) sin(alpha)  as a first-order system  y = (alpha, alpha'):
//    y0' = y1
//    y1' = -(g/l) sin(y0)
// The right-hand side is written once as the template T_evaluate:
//   with T = double it evaluates f, with T = AutoDiff<2> it gives f' (the matrix Newton needs),
//   so no derivative is written by hand.  (class from the lecture, section 18)
class PendulumAD : public NonlinearFunction
{
private:
  double m_length;
  double m_gravity;

public:
  PendulumAD(double length, double gravity = 9.81) : m_length(length), m_gravity(gravity) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<2>> x_ad(2);
    Vector<AutoDiff<2>> f_ad(2);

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
    f(1) = -m_gravity/m_length*sin(x(0));
  }
};


// two uses:
//   test_pendulum jac alpha           prints the 2x2 matrix f'(alpha, 0) from AutoDiff (17 digits)
//   test_pendulum steps tend alpha0 [length] [method]
//       solves the pendulum from y = (alpha0, 0) and prints  t  alpha  alpha'
//       (method: EE, IM, IE or CN; defaults: length 1, CN)
int main(int argc, char ** argv)
{
  std::cout << std::setprecision(17);

  if (argc > 1 && std::string(argv[1]) == "jac")
  {
    double alpha = (argc > 2) ? std::stod(argv[2]) : 0.5;
    PendulumAD pendulum(1.0);
    Vector<> x = { alpha, 0.0 };
    Matrix<> df(2, 2);
    pendulum.evaluateDeriv(x, df);
    std::cout << df(0,0) << " " << df(0,1) << std::endl;
    std::cout << df(1,0) << " " << df(1,1) << std::endl;
    return 0;
  }

  int steps = (argc > 1) ? std::stoi(argv[1]) : 1000;
  double tend = (argc > 2) ? std::stod(argv[2]) : 10.0;
  double alpha0 = (argc > 3) ? std::stod(argv[3]) : 0.1;
  double length = (argc > 4) ? std::stod(argv[4]) : 1.0;
  std::string method = (argc > 5) ? argv[5] : "CN";
  double tau = tend / steps;

  Vector<> y = { alpha0, 0.0 };
  auto rhs = std::make_shared<PendulumAD>(length);

  std::shared_ptr<TimeStepper> stepper;
  if (method == "EE")
    stepper = std::make_shared<ExplicitEuler>(rhs);
  else if (method == "IM")
    stepper = std::make_shared<ImprovedEuler>(rhs);
  else if (method == "IE")
    stepper = std::make_shared<ImplicitEuler>(rhs);
  else
    stepper = std::make_shared<CrankNicolson>(rhs);

  std::cout << 0.0 << " " << y(0) << " " << y(1) << std::endl;
  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);
    std::cout << (i+1) * tau << " " << y(0) << " " << y(1) << std::endl;
  }
}
