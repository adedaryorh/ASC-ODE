#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <memory>

#include "timestepper.hpp"

namespace ASC_ode {
  using namespace nanoblas;

  // Explicit Runge-Kutta method for a Butcher tableau (a, b, c), exercise of section 19.
  // The matrix a must be strictly lower triangular: stage j only needs the slopes k^0 ... k^{j-1}
  // that are already known, so no equation has to be solved (no Newton), only s evaluations of f:
  //     k^j = f( y_n + tau * sum_{l<j} a_jl k^l ),      y_{n+1} = y_n + tau * sum_j b_j k^j
  // The constructor is the same as for ImplicitRungeKutta, so both can be exchanged.
  // (c is not used: our right-hand sides do not depend on t explicitly, see the RC circuit in section 17.)
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;
    int m_stages;
    int m_n;
    Vector<> m_k;       // all stage slopes, stage j in m_k(j*n ... (j+1)*n)
    Vector<> m_ystage;  // argument of f for the current stage
  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<> &a, const Vector<> &b, const Vector<> &c)
    : TimeStepper(rhs), m_a(a), m_b(b), m_c(c),
      m_stages(c.size()), m_n(rhs->dimX()), m_k(m_stages*m_n), m_ystage(m_n)
    {
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j,l) != 0.0)
            throw std::invalid_argument("ExplicitRungeKutta: a must be strictly lower triangular");
    }

    void doStep(double tau, VectorView<double> y) override
    {
      for (int j = 0; j < m_stages; j++)
      {
        m_ystage = y;
        for (int l = 0; l < j; l++)
          m_ystage += tau * m_a(j,l) * m_k.range(l*m_n, (l+1)*m_n);
        this->m_rhs->evaluate(m_ystage, m_k.range(j*m_n, (j+1)*m_n));
      }
      for (int j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
    }
  };


  // Butcher tableaus of three explicit methods (classical RK4 as in the lecture)
  inline Matrix<double> RK2a { { 0.0, 0.0 }, { 0.5, 0.0 } };        // explicit mid-point
  inline Vector<> RK2b { 0.0, 1.0 };
  inline Vector<> RK2c { 0.0, 0.5 };

  inline Matrix<double> RK4a { { 0.0, 0.0, 0.0, 0.0 }, { 0.5, 0.0, 0.0, 0.0 },
                               { 0.0, 0.5, 0.0, 0.0 }, { 0.0, 0.0, 1.0, 0.0 } };
  inline Vector<> RK4b { 1.0/6, 1.0/3, 1.0/3, 1.0/6 };
  inline Vector<> RK4c { 0.0, 0.5, 0.5, 1.0 };
}

#endif
