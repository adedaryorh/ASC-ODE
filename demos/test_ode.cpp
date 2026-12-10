#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


class MassSpring : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring(double m, double k) : mass(m), stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness/mass*x(0);
  }
  
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -stiffness/mass;
  }
};


// optional command line:  test_ode [steps] [tend] [method]    (method: EE, IM, IE or G3; default 100, 4 pi, G3)
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 100;
  double tend = (argc > 2) ? std::stod(argv[2]) : 4*std::numbers::pi;
  std::string method = (argc > 3) ? argv[3] : "G3";
  double tau = tend/steps;
  std::cout << std::setprecision(15);

  Vector<> y = { 1, 0 };  // initializer list
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  // choose one of the time-stepping methods (EE and IE as in the lecture, G3 is the default of the demo):
  std::shared_ptr<TimeStepper> stepper;
  if (method == "EE")
    stepper = std::make_shared<ExplicitEuler>(rhs);
  else if (method == "CN")
    stepper = std::make_shared<CrankNicolson>(rhs);
  else if (method == "IM")
    stepper = std::make_shared<ImprovedEuler>(rhs);
  else if (method == "IE")
    stepper = std::make_shared<ImplicitEuler>(rhs);
  else
  {
    // 3-stage Gauss-Legendre, points tabulated, compute a and b
    auto [Gauss3a,Gauss3b] = computeABfromC (Gauss3c);
    stepper = std::make_shared<ImplicitRungeKutta>(rhs, Gauss3a, Gauss3b, Gauss3c);
  }

  // other methods of the demo:
  // 2-stage Gauss-Legendre, tabulated Butcher tableau
  // ImplicitRungeKutta stepper(rhs, Gauss2a, Gauss2b, Gauss2c);

  /*
  // Gauss-Legendre of arbitrary order
  int stages = 5;
  Vector<> c(stages), b1(stages);
  GaussLegendre(c, b1);
  auto [a, b] = computeABfromC(c);
  ImplicitRungeKutta stepper(rhs, a, b, c);
  */

  /*
  // Radau IIA of arbitrary order
  int stages = 5;
  Vector<> c(stages), b1(stages);
  GaussRadau(c, b1);
  auto [a, b] = computeABfromC(c);
  ImplicitRungeKutta stepper(rhs, a, b, c);
  */


  std::ofstream outfile ("output_test_ode.txt");
  std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
  outfile << 0.0 << "  " << y(0) << " " << y(1) << std::endl;

  for (int i = 0; i < steps; i++)
  {
     stepper->doStep(tau, y);

     std::cout << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
     outfile << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
  }
}
