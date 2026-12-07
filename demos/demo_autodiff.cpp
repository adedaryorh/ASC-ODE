#include <iostream>
#include <autodiff.hpp>


using namespace ASC_ode;


template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}

int main()
{
  double x = 1, y = 2;
  AutoDiff<2> adx = Variable<0>(x);
  AutoDiff<2> ady = Variable<1>(y);

  std::cout << "adx = " << adx << std::endl;
  std::cout << "ady = " << ady << std::endl;

  AutoDiff<2> prod = adx * ady;
  std::cout << "prod = " << prod << std::endl;

  AutoDiff<2> summ = adx + ady;
  std::cout << "summ = " << summ << std::endl;

  std::cout << "func1(adx, ady) = " << func1(adx, ady) << std::endl;

  double eps = 1e-8;
  std::cout << "numdiff df/dx = " << (func1(x + eps, y) - func1(x-eps, y)) / (2*eps) << std::endl;
  std::cout << "numdiff df/dy = " << (func1(x, y + eps) - func1(x, y-eps)) / (2*eps) << std::endl;

  {
    // we can do second derivatives:
    AutoDiff<1, AutoDiff<1>> addx{Variable<0>(2)};
    std::cout << "addx = " << addx << std::endl;
    // func = x*x
    // func' = 2*x
    // func'' = 2
    AutoDiff<1, AutoDiff<1>> square = addx * addx;
    std::cout << "addx*addx = " << square << std::endl;
    std::cout << "second derivative of x*x = "
              << square.deriv()[0].deriv()[0] << std::endl;
    // Nested sine uses the cosine overload for its inner derivative.
    std::cout << "sin(addx) = " << sin(addx) << std::endl;
  }
  return 0;
}