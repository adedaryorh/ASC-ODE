#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode {
  using namespace nanoblas;

  // A time-stepper which also estimates its local error (section 20, interface suggested in the lecture).
  class EmbeddedTimeStepper : public TimeStepper
  {
  public:
    using TimeStepper::TimeStepper;
    // advances y by tau, returns the estimated local error
    virtual double doStepWithError (double tau, VectorView<double> y) = 0;
    // order p of the method used for the error estimate
    virtual int order() const = 0;
  };


  // Embedded explicit Runge-Kutta method: one set of stages k^j, two weight vectors b and bhat,
  //     y_{n+1}    = y_n + tau sum_j b_j k^j        (order p+1, we continue with this one)
  //     yhat_{n+1} = y_n + tau sum_j bhat_j k^j     (order p, only used for the error estimate)
  //     errest     = || y_{n+1} - yhat_{n+1} || = tau || sum_j (b_j - bhat_j) k^j ||
  // The estimate costs no additional evaluation of f. a must be strictly lower triangular.
  class EmbeddedExplicitRungeKutta : public EmbeddedTimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_bhat, m_c;
    int m_order;
    int m_stages;
    int m_n;
    Vector<> m_k;        // all stage slopes, stage j in m_k(j*n ... (j+1)*n)
    Vector<> m_ystage;
    Vector<> m_diff;     // sum_j (b_j - bhat_j) k^j
  public:
    EmbeddedExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<> &a, const Vector<> &b, const Vector<> &bhat, const Vector<> &c, int order)
    : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_bhat(bhat), m_c(c), m_order(order),
      m_stages(c.size()), m_n(rhs->dimX()), m_k(m_stages*m_n), m_ystage(m_n), m_diff(m_n)
    {
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j,l) != 0.0)
            throw std::invalid_argument("EmbeddedExplicitRungeKutta: a must be strictly lower triangular");
    }

    int order() const override { return m_order; }

    double doStepWithError(double tau, VectorView<double> y) override
    {
      for (int j = 0; j < m_stages; j++)
      {
        m_ystage = y;
        for (int l = 0; l < j; l++)
          m_ystage += tau * m_a(j,l) * m_k.range(l*m_n, (l+1)*m_n);
        this->m_rhs->evaluate(m_ystage, m_k.range(j*m_n, (j+1)*m_n));
      }

      m_diff = 0.0;
      for (int j = 0; j < m_stages; j++)
        m_diff += (m_b(j) - m_bhat(j)) * m_k.range(j*m_n, (j+1)*m_n);
      double errest = 0;
      for (int i = 0; i < m_n; i++)
        errest += m_diff(i) * m_diff(i);
      errest = tau * std::sqrt(errest);

      for (int j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
      return errest;
    }

    // a TimeStepper step without the estimate
    void doStep(double tau, VectorView<double> y) override { doStepWithError(tau, y); }
  };


  // numbers of accepted and rejected steps: the main measure of efficiency
  struct AdaptiveStatistics
  {
    int accepted = 0;
    int rejected = 0;
  };

  // Solves y' = f(y) from t = 0 to tend with automatic step-size control (section 20).
  // tau is the first step, tol the tolerance: a step is accepted if errest <= tau * tol,
  // i.e. the error per unit time is about tol. The callback is called after every accepted step.
  inline AdaptiveStatistics SolveODE_Adaptive (EmbeddedTimeStepper & stepper,
                                               double tend, double tau, double tol,
                                               VectorView<double> y,
                                               std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    AdaptiveStatistics stat;
    Vector<> y1(y.size());
    double t = 0;
    int p = stepper.order();

    while (t < tend)
    {
      tau = std::min(tau, tend - t);          // do not step beyond tend
      y1 = y;
      double errest;
      try
      {
        errest = stepper.doStepWithError(tau, y1);
      }
      catch (std::exception & e)              // Newton did not converge: smaller step, y is untouched
      {
        stat.rejected++;
        tau *= 0.5;
        if (tau < 1e-14) throw std::runtime_error("SolveODE_Adaptive: time-step too small");
        continue;
      }

      // new step from errest ~ tau^(p+1): aim at errest = 0.5 * tau_new * tol, change limited to [0.2, 5]
      double factor = (errest > 0) ? std::pow(0.5 * tau * tol / errest, 1.0 / p) : 5.0;
      factor = std::min(5.0, std::max(0.2, factor));

      if (errest <= tau * tol)
      {
        t += tau;                              // accept the step, continue with the more accurate solution
        y = y1;
        stat.accepted++;
        if (callback) callback(t, y);
      }
      else
        stat.rejected++;                       // reject: y stays, repeat with a smaller step

      tau *= factor;
      if (tau < 1e-14) throw std::runtime_error("SolveODE_Adaptive: time-step too small");
    }
    return stat;
  }


  // Bogacki-Shampine pair of orders 3 and 2 (last row of a equals b: "first same as last")
  inline Matrix<double> BSa { { 0.0,   0.0,  0.0, 0.0 },
                              { 0.5,   0.0,  0.0, 0.0 },
                              { 0.0,   0.75, 0.0, 0.0 },
                              { 2.0/9, 1.0/3, 4.0/9, 0.0 } };
  inline Vector<> BSb    { 2.0/9, 1.0/3, 4.0/9, 0.0 };       // order 3
  inline Vector<> BSbhat { 7.0/24, 0.25, 1.0/3, 1.0/8 };     // order 2
  inline Vector<> BSc    { 0.0, 0.5, 0.75, 1.0 };
}

#endif
