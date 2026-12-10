#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
#include <string>
#include <random>

#include "mass_spring.hpp"
#include "Newmark.hpp"

// Exact against numerical derivative of MSS_Function (exercise of section 21).
//   test_mss_deriv n steps
// chain: fixed point - mass 1 - ... - mass n (springs between neighbours, 3D, gravity), masses at random positions.
// 1. prints the largest difference of the exact and the numerical Jacobian
// 2. simulates the chain with SolveODE_Alpha (rho_inf = 0.8, 1 time unit, `steps` steps) with both
//    derivatives and prints the largest difference of the final states and the two run times.
int main(int argc, char ** argv)
{
  int n = (argc > 1) ? std::stoi(argv[1]) : 3;
  int steps = (argc > 2) ? std::stoi(argv[2]) : 100;
  std::cout << std::setprecision(6);

  MassSpringSystem<3> mss;
  mss.setGravity({0, 0, -9.81});
  auto prev = mss.addFix({ { 0.0, 0.0, 0.0 } });
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> rnd(-0.2, 0.2);
  for (int i = 1; i <= n; i++)
    {
      auto m = mss.addMass({ 1.0 + 0.1*i, { 1.0*i + rnd(gen), rnd(gen), rnd(gen) } });
      mss.addSpring({ 1.0, 50.0 + 10*i, { prev, m } });
      prev = m;
    }

  MSS_Function<3> f(mss);
  size_t dim = f.dimX();
  Vector<> x(dim), dx(dim), ddx(dim);
  mss.getState(x, dx, ddx);

  Matrix<> dex(dim, dim), dnum(dim, dim);
  f.useExactDerivative = true;  f.evaluateDeriv(x, dex);
  f.useExactDerivative = false; f.evaluateDeriv(x, dnum);
  double dmax = 0, scale = 0;
  for (size_t i = 0; i < dim; i++)
    for (size_t j = 0; j < dim; j++)
      {
        dmax = std::max(dmax, std::abs(dex(i,j)-dnum(i,j)));
        scale = std::max(scale, std::abs(dex(i,j)));
      }
  std::cout << "jacobian " << dim << "x" << dim << ": largest entry " << scale << ", largest difference exact-numerical " << dmax << std::endl;

  Vector<> xs0(dim), xs1(dim);
  double secs[2];
  for (int k = 0; k < 2; k++)
    {
      f.useExactDerivative = (k == 0);
      Vector<> xx(dim), vv(dim), aa(dim);
      mss.getState(xx, vv, aa);
      auto mass = std::make_shared<IdentityFunction>(dim);
      auto func = std::make_shared<MSS_Function<3>>(mss);
      func->useExactDerivative = (k == 0);
      auto t0 = std::chrono::steady_clock::now();
      SolveODE_Alpha(1.0, steps, 0.8, xx, vv, aa, func, mass);
      secs[k] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (k == 0) xs0 = xx; else xs1 = xx;
    }
  double xdiff = 0;
  for (size_t i = 0; i < dim; i++) xdiff = std::max(xdiff, std::abs(xs0(i)-xs1(i)));
  std::cout << "simulation: largest difference of the final states " << xdiff
            << ", time exact " << secs[0] << " s, numerical " << secs[1] << " s" << std::endl;
}
