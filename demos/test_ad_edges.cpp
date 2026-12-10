#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include <autodiff.hpp>

using namespace ASC_ode;


// Edge cases for the operators and functions of autodiff.hpp:
// where do value and gradient stop being useful?
// Every line:  description  value  df/dx  (17 digits; inf and nan are printed as such)
int main()
{
  std::cout << std::setprecision(17);

  auto print = [](const std::string & name, const AutoDiff<1> & f)
  {
    std::cout << name << " " << f.value() << " " << f.deriv()[0] << std::endl;
  };

  auto var = [](double v) -> AutoDiff<1> { return Variable<0>(v); };

  // 1. domain of log
  print("log(x)_at_x=1",            log(var(1.0)));
  print("log(x)_at_x=0",            log(var(0.0)));
  print("log(x)_at_x=-1",           log(var(-1.0)));

  // 2. division by zero
  print("1/x_at_x=0.001",           1.0 / var(0.001));
  print("1/x_at_x=0",               1.0 / var(0.0));

  // 3. overflow
  print("exp(x)_at_x=700",          exp(var(700.0)));
  print("exp(x)_at_x=800",          exp(var(800.0)));
  print("exp(exp(x))_at_x=6",       exp(exp(var(6.0))));
  print("exp(exp(x))_at_x=7",       exp(exp(var(7.0))));

  // 4. the value is fine, but the gradient overflows (-1/y^2 for tiny y)
  print("1/x_at_x=1e-160",          1.0 / var(1e-160));

  // 5. cancellation: (1 - cos(x)) / x^2 near x = 0 (the exact value is 1/2, derivative 0)
  AutoDiff<1> x1 = var(1e-4);
  print("(1-cos(x))/x^2_at_x=1e-4", (1.0 - cos(x1)) / (x1 * x1));
  AutoDiff<1> x2 = var(1e-8);
  print("(1-cos(x))/x^2_at_x=1e-8", (1.0 - cos(x2)) / (x2 * x2));

  // 6. a function that is not differentiable at the point: sqrt(x*x) = |x| at x = 0.
  //    AutoDiff has no sqrt; we use  x * x  and take the derivative of |x| as the rule gives it:
  //    (x*x)' = 2x = 0 at x = 0, which is a *possible* derivative of |x| there, not the only one.
  AutoDiff<1> z = var(0.0);
  print("x*x_at_x=0",               z * z);
}
