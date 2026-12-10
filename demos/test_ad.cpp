#include <iostream>
#include <iomanip>
#include <string>
#include <numbers>

#include <autodiff.hpp>

using namespace ASC_ode;


// the same function as in demo_autodiff.cpp, written once as a template
template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}


// prints  y  f  df/dx  df/dy   (all with 17 digits) for f(x,y) = x sin(y), x fixed,
// y = 0, ..., 2 pi in n steps.
// The derivatives come from AutoDiff and are not rounded to 6 digits as in demo_autodiff.
// command line:  test_ad [n] [x]      defaults: n = 200, x = 1.5
int main(int argc, char ** argv)
{
  int n = (argc > 1) ? std::stoi(argv[1]) : 200;
  double x = (argc > 2) ? std::stod(argv[2]) : 1.5;
  std::cout << std::setprecision(17);

  for (int i = 0; i <= n; i++)
  {
    double y = 2*std::numbers::pi * i / n;
    AutoDiff<2> adx = Variable<0>(x);
    AutoDiff<2> ady = Variable<1>(y);
    AutoDiff<2> f = func1(adx, ady);
    std::cout << y << " " << f.value() << " " << f.deriv()[0] << " " << f.deriv()[1] << std::endl;
  }
}
