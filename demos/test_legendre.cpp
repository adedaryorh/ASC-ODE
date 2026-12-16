#include <iostream>
#include <iomanip>
#include <string>
#include <vector>

#include <autodiff.hpp>

using namespace ASC_ode;


// Legendre polynomials, recursion from the lecture:
//   P_0 = 1,  P_1 = x,  P_n = ((2n-1)/n) x P_{n-1} - ((n-1)/n) P_{n-2}
// written once for any number type T: with double we get the values,
// with AutoDiff<1> we get the values and the derivatives.
template <typename T>
void LegendrePolynomials(int n, T x, std::vector<T>& P)
{
  if (n < 0)
  {
    P.clear();
    return;
  }
  P.resize(n + 1);
  P[0] = T(1);
  if (n == 0) return;
  P[1] = x;
  for (int k = 2; k <= n; ++k)
  {
    P[k] = ((T(2 * k - 1) * x * P[k - 1]) - T(k - 1) * P[k - 2]) / T(k);
  }
}


// prints one line for every x in [-1, 1] (steps intervals):
//   x  P_0 ... P_5  P_0' ... P_5'          (17 digits, derivatives by AutoDiff)
// command line:  test_legendre [steps]      default: 200
int main(int argc, char ** argv)
{
  int steps = (argc > 1) ? std::stoi(argv[1]) : 200;
  const int n = 5;
  std::cout << std::setprecision(17);

  for (int i = 0; i <= steps; i++)
  {
    double x = -1.0 + 2.0 * i / steps;

    std::vector<AutoDiff<1>> P;
    LegendrePolynomials(n, AutoDiff<1>(Variable<0>(x)), P);

    std::cout << x;
    for (int k = 0; k <= n; k++) std::cout << " " << P[k].value();
    for (int k = 0; k <= n; k++) std::cout << " " << P[k].deriv()[0];
    std::cout << std::endl;
  }
}
