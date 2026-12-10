#include <iostream>
#include <iomanip>
#include <string>

#include <autodiff.hpp>

using namespace ASC_ode;


// Tests the operators and functions we added to autodiff.hpp.
// Every line:  name  value  df/dx  df/dy   (17 digits), at the point (x, y).
// command line:  test_ad_ops [x] [y]      defaults: x = 1.3, y = 0.7
int main(int argc, char ** argv)
{
  double x = (argc > 1) ? std::stod(argv[1]) : 1.3;
  double y = (argc > 2) ? std::stod(argv[2]) : 0.7;
  std::cout << std::setprecision(17);

  AutoDiff<2> adx = Variable<0>(x);
  AutoDiff<2> ady = Variable<1>(y);

  auto print = [](const std::string & name, const AutoDiff<2> & f)
  {
    std::cout << name << " " << f.value() << " " << f.deriv()[0] << " " << f.deriv()[1] << std::endl;
  };

  print("x-y",       adx - ady);
  print("x/y",       adx / ady);
  print("2.0*x",     2.0 * adx);
  print("x/3.0",     adx / 3.0);
  print("5.0/y",     5.0 / ady);
  print("cos(x)",    cos(adx));
  print("exp(y)",    exp(ady));
  print("log(x)",    log(adx));
  print("combined",  adx * exp(ady) / log(adx) - cos(adx - ady));
}
