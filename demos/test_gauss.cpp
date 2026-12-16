#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <cmath>
#include <numbers>

#include <autodiff.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// Legendre polynomials, recursion from the lecture (the same template as in test_legendre):
//   P_0 = 1,  P_1 = x,  P_n = ((2n-1)/n) x P_{n-1} - ((n-1)/n) P_{n-2}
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


// Exercise of section 19: the Gauss points are the roots of the Legendre polynomial P_s.
// Newton's method  x <- x - P_s(x) / P_s'(x)  with P_s and P_s' from AutoDiff<1>,
// start values x_j = cos( pi (j + 3/4) / (s + 1/2) ),  j = 0 ... s-1  (lecture).
// The roots lie in [-1,1]; the Gauss points on [0,1] are (x + 1) / 2.
//
// command line:  test_gauss s
// prints three lines, each with s numbers (17 digits):
//   1. our Gauss points on [0,1] in ascending order (Newton + AutoDiff)
//   2. the points of the lecturer's GaussLegendre
//   3. the number of Newton steps for each of our points
int main(int argc, char ** argv)
{
  int s = (argc > 1) ? std::stoi(argv[1]) : 3;
  std::cout << std::setprecision(17);

  std::vector<double> ours(s);
  std::vector<int> iterations(s);
  for (int j = 0; j < s; j++)
  {
    double x = std::cos(std::numbers::pi * (j + 0.75) / (s + 0.5));   // start value
    int it = 0;
    for ( ; it < 50; it++)
    {
      std::vector<AutoDiff<1>> P;
      LegendrePolynomials(s, AutoDiff<1>(Variable<0>(x)), P);
      double dx = P[s].value() / P[s].deriv()[0];
      x -= dx;
      if (std::abs(dx) < 1e-15) { it++; break; }
    }
    ours[s-1-j] = (x + 1) / 2;       // j = 0 is the largest root: store ascending
    iterations[s-1-j] = it;
  }

  Vector<> c(s), w(s);
  GaussLegendre(c, w);

  for (int j = 0; j < s; j++) std::cout << ours[j] << " ";
  std::cout << std::endl;
  for (int j = 0; j < s; j++) std::cout << c(j) << " ";
  std::cout << std::endl;
  for (int j = 0; j < s; j++) std::cout << iterations[j] << " ";
  std::cout << std::endl;
}
