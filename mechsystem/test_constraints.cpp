#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <memory>

#include "mass_spring.hpp"
#include "Newmark.hpp"

// Distance constraints with Lagrange parameters in the MassSpringSystem (exercise of section 21).
//   test_constraints          runs four tests and prints their results (one per line, "name value ...")
// 1. pendulum hanging at rest: lambda = -g/(2l) (force on the mass: 2 lambda (p1-p2), p1-p2 = (0,0,-l))
// 2. pendulum swinging: start 60 degrees, rho_inf = 0.8: largest |c| and the position at t = 2 against the angle ODE
//    alpha'' = -(g/l) sin(alpha) (classical Runge-Kutta with a tiny step)
// 3. double pendulum (two constraints): largest |c| of both, lambda at the start (consistent start)
// 4. exact against numerical Jacobian of MSS_Function with one spring and two constraints, lambda != 0

static void simulate (MassSpringSystem<3> & mss, double tend, int steps, double rho, std::vector<double> & cmax,
                      Vector<> & x, Vector<> & dx, Vector<> & ddx)
{
  size_t dim = mss.stateDim();
  mss.getState (x, dx, ddx);
  auto func = std::make_shared<MSS_Function<3>> (mss);
  auto mass = std::make_shared<Projector> (dim, 0, 3*mss.masses().size());
  cmax.assign(mss.constraints().size(), 0.0);
  SolveODE_Alpha (tend, steps, rho, x, dx, ddx, func, mass,
                  [&](double t, VectorView<double> xs) {
                    for (size_t k = 0; k < mss.constraints().size(); k++)
                      {
                        auto [c1,c2] = mss.constraints()[k].connectors;
                        Vec<3> p1, p2;
                        if (c1.type == Connector::FIX) p1 = mss.fixes()[c1.nr].pos; else for (int a = 0; a < 3; a++) p1(a) = xs(3*c1.nr+a);
                        if (c2.type == Connector::FIX) p2 = mss.fixes()[c2.nr].pos; else for (int a = 0; a < 3; a++) p2(a) = xs(3*c2.nr+a);
                        Vec<3> d = p1-p2;
                        double L = mss.constraints()[k].length;
                        cmax[k] = std::max(cmax[k], std::abs(dotD(d, d) - L*L));
                      }
                  });
  mss.setState (x, dx, ddx);
}

int main()
{
  std::cout << std::setprecision(6);
  double g = 9.81;

  // 1. hanging at rest
  {
    MassSpringSystem<3> mss;
    mss.setGravity({0, 0, -g});
    auto f = mss.addFix({ { 0.0, 0.0, 0.0 } });
    auto m = mss.addMass({ 1.0, { 0.0, 0.0, -1.0 } });
    mss.addConstraint({ 1.0, { m, f } });
    makeConsistent (mss);
    std::cout << "hanging_lambda " << mss.lambdas()[0] << " expected " << -g/2 << " acceleration " << mss.masses()[0].acc(2) << std::endl;
  }

  // 2. swinging pendulum against the angle ODE
  {
    double l = 1.0, a0 = M_PI/3;
    MassSpringSystem<3> mss;
    mss.setGravity({0, 0, -g});
    auto f = mss.addFix({ { 0.0, 0.0, 0.0 } });
    auto m = mss.addMass({ 1.0, { l*std::sin(a0), 0.0, -l*std::cos(a0) } });
    mss.addConstraint({ l, { m, f } });
    makeConsistent (mss);
    double lambda0 = mss.lambdas()[0], expected0 = g*(-l*std::cos(a0))/(2*l*l);
    std::vector<double> cmax;
    Vector<> x(mss.stateDim()), dx(mss.stateDim()), ddx(mss.stateDim());
    simulate (mss, 2.0, 400, 0.8, cmax, x, dx, ddx);

    double al = a0, om = 0, dt = 1e-4;           // angle ODE, classical Runge-Kutta
    auto rhs = [&](double a, double o, double & da, double & dom) { da = o; dom = -g/l*std::sin(a); };
    for (int i = 0; i < 20000; i++)
      {
        double k1a, k1o, k2a, k2o, k3a, k3o, k4a, k4o;
        rhs(al, om, k1a, k1o);
        rhs(al+dt/2*k1a, om+dt/2*k1o, k2a, k2o);
        rhs(al+dt/2*k2a, om+dt/2*k2o, k3a, k3o);
        rhs(al+dt*k3a, om+dt*k3o, k4a, k4o);
        al += dt/6*(k1a+2*k2a+2*k3a+k4a);
        om += dt/6*(k1o+2*k2o+2*k3o+k4o);
      }
    std::cout << "swing_lambda0 " << lambda0 << " expected " << expected0
              << " max|c| " << cmax[0]
              << " position_error_at_t2 " << std::hypot(x(0) - l*std::sin(al), x(2) + l*std::cos(al)) << std::endl;
  }

  // 3. double pendulum with two constraints
  {
    MassSpringSystem<3> mss;
    mss.setGravity({0, 0, -g});
    auto f = mss.addFix({ { 0.0, 0.0, 0.0 } });
    auto m1 = mss.addMass({ 1.0, { 0.6, 0.0, -0.8 } });
    auto m2 = mss.addMass({ 1.0, { 1.4, 0.0, -0.8 } });
    mss.addConstraint({ 1.0, { f, m1 } });
    mss.addConstraint({ 0.8, { m1, m2 } });
    makeConsistent (mss);
    double l1 = mss.lambdas()[0], l2 = mss.lambdas()[1];
    std::vector<double> cmax;
    Vector<> x(mss.stateDim()), dx(mss.stateDim()), ddx(mss.stateDim());
    simulate (mss, 2.0, 400, 0.8, cmax, x, dx, ddx);
    std::cout << "double_pendulum lambda0 " << l1 << " " << l2 << " max|c1| " << cmax[0] << " max|c2| " << cmax[1] << std::endl;
  }

  // 4. exact against numerical Jacobian
  {
    MassSpringSystem<3> mss;
    mss.setGravity({0, 0, -g});
    auto f = mss.addFix({ { 0.0, 0.0, 0.0 } });
    auto m1 = mss.addMass({ 1.0, { 1.0, 0.2, 0.0 } });
    auto m2 = mss.addMass({ 2.0, { 2.0, -0.1, 0.3 } });
    mss.addSpring({ 1.0, 50.0, { m1, m2 } });
    double L1 = std::sqrt(1.04);
    mss.addConstraint({ L1, { f, m1 } });
    mss.addConstraint({ std::sqrt(1.18), { m1, m2 } });
    makeConsistent (mss);
    std::vector<double> cmax;
    Vector<> x(mss.stateDim()), dx(mss.stateDim()), ddx(mss.stateDim());
    simulate (mss, 0.3, 30, 0.8, cmax, x, dx, ddx);      // lambda is not zero and not at the start value
    size_t dim = mss.stateDim();
    MSS_Function<3> func(mss);
    Matrix<> Je(dim, dim), Jn(dim, dim);
    func.evaluateDeriv (x, Je);
    func.evaluateDerivNumerical (x, Jn);
    double big = 0, diff = 0;
    for (size_t i = 0; i < dim; i++)
      for (size_t j = 0; j < dim; j++)
        { big = std::max(big, std::abs(Je(i,j))); diff = std::max(diff, std::abs(Je(i,j)-Jn(i,j))); }
    std::cout << "jacobian dim " << dim << " largest_entry " << big << " largest_difference " << diff
              << " lambda " << x(6) << " " << x(7) << std::endl;
  }
}
