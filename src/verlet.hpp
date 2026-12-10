#ifndef VERLET_HPP
#define VERLET_HPP

#include <memory>

#include "timestepper.hpp"

namespace ASC_ode {
  using namespace nanoblas;

  // Stormer-Verlet method (section 21, exercise) for  x'' = a(x), written as the first-order system
  //     y = (x, v),    y' = f(y) = (v, a(x)),
  // so that it can be exchanged with the other TimeSteppers (explicit Euler, implicit Euler, Crank-Nicolson, ...).
  // The acceleration does not depend on v, so a(x) is the second half of f(y):
  //     v_{n+1/2} = v_n + tau/2 a(x_n)
  //     x_{n+1}   = x_n + tau v_{n+1/2}
  //     v_{n+1}   = v_{n+1/2} + tau/2 a(x_{n+1})
  // Explicit, second order, symplectic. (The acceleration at the end of a step is the one at the start of
  // the next step; we do not reuse it, so we evaluate the force twice per step.)
  class StormerVerlet : public TimeStepper
  {
    int m_n;                // number of positions: the state has dimension 2 m_n
    Vector<> m_f, m_y;
  public:
    StormerVerlet(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs), m_n(rhs->dimX()/2), m_f(rhs->dimF()), m_y(rhs->dimX()) {}

    void doStep(double tau, VectorView<double> y) override
    {
      m_rhs->evaluate(y, m_f);                                   // second half: a(x_n)
      m_y = y;
      for (int i = 0; i < m_n; i++)
        m_y(m_n + i) += 0.5 * tau * m_f(m_n + i);                // v_{n+1/2}
      for (int i = 0; i < m_n; i++)
        m_y(i) += tau * m_y(m_n + i);                            // x_{n+1}
      m_rhs->evaluate(m_y, m_f);                                 // a(x_{n+1})
      for (int i = 0; i < m_n; i++)
        m_y(m_n + i) += 0.5 * tau * m_f(m_n + i);                // v_{n+1}
      y = m_y;
    }
  };
}

#endif
