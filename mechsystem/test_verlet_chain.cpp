#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
#include <random>
#include <memory>

#include "mass_spring.hpp"
#include "verlet.hpp"

// Stability of Stormer-Verlet for a chain of masses and springs (exercise of section 21).
//   test_verlet_chain matrix n k m            prints the matrix A of the linearized system  x'' = -A x
//   test_verlet_chain run n k m T tau1 tau2.. simulates T time units with each step size tau, prints the largest |x|
// The chain: fixed point - n masses m - fixed point, n+1 springs (stiffness k, rest length 1), no gravity,
// at rest in equilibrium (masses at 1, 2, ..., n). We push the masses by a small random start displacement along x.

// first-order system y = (x, v),  y' = (v, a(x))  built from MSS_Function (which returns the accelerations)
class SecondOrder : public NonlinearFunction
{
  std::shared_ptr<MSS_Function<3>> m_acc;
  size_t m_n;
public:
  SecondOrder(std::shared_ptr<MSS_Function<3>> acc) : m_acc(acc), m_n(acc->dimX()) {}
  size_t dimX() const override { return 2*m_n; }
  size_t dimF() const override { return 2*m_n; }
  void evaluate (VectorView<double> y, VectorView<double> f) const override
  {
    f.range(0, m_n) = y.range(m_n, 2*m_n);
    m_acc->evaluate(y.range(0, m_n), f.range(m_n, 2*m_n));
  }
  void evaluateDeriv (VectorView<double>, MatrixView<double>) const override
  {
    throw std::runtime_error("SecondOrder: Verlet is explicit, it does not need the derivative");
  }
};

int main(int argc, char ** argv)
{
  if (argc < 5) { std::cerr << "usage: test_verlet_chain matrix|run n k m [T tau...]" << std::endl; return 1; }
  std::string mode = argv[1];
  int n = std::stoi(argv[2]);
  double k = std::stod(argv[3]), mass = std::stod(argv[4]);

  MassSpringSystem<3> mss;
  mss.setGravity({0, 0, 0});
  auto prev = mss.addFix({ { 0.0, 0.0, 0.0 } });
  for (int i = 1; i <= n; i++)
    {
      auto m = mss.addMass({ mass, { 1.0*i, 0.0, 0.0 } });
      mss.addSpring({ 1.0, k, { prev, m } });
      prev = m;
    }
  auto last = mss.addFix({ { n + 1.0, 0.0, 0.0 } });
  mss.addSpring({ 1.0, k, { prev, last } });

  auto acc = std::make_shared<MSS_Function<3>>(mss);
  size_t dim = 3*n;

  if (mode == "matrix")
    {
      // exact Jacobian d a / d x at the equilibrium; A = -J; we print the entries of the x-directions
      Vector<> x(dim), dx(dim), ddx(dim);
      mss.getState(x, dx, ddx);
      Matrix<> J(dim, dim);
      acc->evaluateDeriv(x, J);
      std::cout << std::setprecision(12);
      for (int i = 0; i < n; i++)
        {
          for (int j = 0; j < n; j++)
            std::cout << -J(3*i, 3*j) << (j+1 < n ? " " : "");
          std::cout << std::endl;
        }
      return 0;
    }

  double T = std::stod(argv[5]);
  auto rhs = std::make_shared<SecondOrder>(acc);
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> rnd(-1e-3, 1e-3);
  Vector<> y0(2*dim);
  y0 = 0.0;
  Vector<> xs(dim), vs(dim), as(dim);
  mss.getState(xs, vs, as);
  y0.range(0, dim) = xs;
  y0.range(dim, 2*dim) = vs;
  for (int i = 0; i < n; i++) y0(3*i) += rnd(gen);

  std::cout << std::setprecision(6);
  for (int a = 6; a < argc; a++)
    {
      double tau = std::stod(argv[a]);
      int steps = (int)std::lround(T / tau);
      StormerVerlet stepper(rhs);
      Vector<> y(y0);
      double maxdev = 0;
      for (int s = 0; s < steps; s++)
        {
          stepper.doStep(tau, y);
          for (int i = 0; i < n; i++) maxdev = std::max(maxdev, std::abs(y(3*i) - (i+1.0)));
          if (!(maxdev < 1e100)) break;     // blown up (or nan)
        }
      std::cout << tau << " " << maxdev << std::endl;
    }
}
