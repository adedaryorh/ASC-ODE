#define CATCH_CONFIG_MAIN
#include <catch2/catch.hpp>
#include "../exercises/models.hpp"
using namespace ASC_ode;
double springError(TimeStepper& solver,int n) {
  Vector<> y={1,0};
  for(int i=0;i<n;i++) solver.doStep(2*std::numbers::pi/n,y);
  return std::hypot(y(0)-1,y(1));
}
void checkOrder(TimeStepper& solver,int p,int n) {
  const double order=std::log2(springError(solver,n)/springError(solver,2*n));
  REQUIRE(std::abs(order-p)<0.1);
}
TEST_CASE("Spring orders over one revolution") {
  auto rhs=std::make_shared<UnitSpring>();
  ExplicitEuler forward(rhs); ImplicitEuler backward(rhs);
  ImprovedEuler midpoint(rhs); CrankNicolson cn(rhs);
  checkOrder(forward,1,512); checkOrder(backward,1,512);
  checkOrder(midpoint,2,512); checkOrder(cn,2,512);
}

#include "../exercises/functions.hpp"
TEST_CASE("AD derivatives agree with analytic formulas") {
  AutoDiff<1> x=Variable<0>(0.5);
  auto expression=log(exp(x))/cos(x);
  REQUIRE(expression.deriv()[0]==Approx(1/std::cos(.5)+.5*std::sin(.5)/std::pow(std::cos(.5),2)));
  REQUIRE(legendre(3,x).deriv()[0]==Approx((15*.25-3)/2));
}

TEST_CASE("AD pendulum Jacobian agrees with analytic formulas") {
  PendulumAD pendulum(9.81);
  Vector<> y={.4,.3}; Matrix<> jac(2,2);
  pendulum.evaluateDeriv(y,jac);
  REQUIRE(jac(0,0)==0); REQUIRE(jac(0,1)==1);
  REQUIRE(jac(1,0)==Approx(-9.81*std::cos(.4))); REQUIRE(jac(1,1)==0);
}
