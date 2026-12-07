#pragma once
#include "timestepper.hpp"
#include <cmath>
#include <numbers>

namespace ASC_ode {
class UnitSpring : public NonlinearFunction {
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate(VectorView<> x, VectorView<> f) const override {
    f(0)=x(1); f(1)=-x(0);
  }
  void evaluateDeriv(VectorView<> x, MatrixView<double> j) const override {
    j=0.; j(0,1)=1; j(1,0)=-1;
  }
};

}
