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

  // Norm of the error vector diff for the step control (section 20, "In practice"):
  //   atol < 0 : Euclidean norm
  //   atol >= 0: scaled norm  ( 1/d sum_k ( diff_k / (atol + rtol |y_k|) )^2 )^(1/2),  which is compared with 1,
  //              so components of very different size (10^-11 ... 10^-1 in the Oregonator) all count
  inline double ErrorNorm (VectorView<double> diff, VectorView<double> y, double atol, double rtol)
  {
    double sum = 0;
    for (size_t k = 0; k < diff.size(); k++)
    {
      double scale = (atol < 0) ? 1.0 : atol + rtol * std::abs(y(k));
      sum += (diff(k) / scale) * (diff(k) / scale);
    }
    return (atol < 0) ? std::sqrt(sum) : std::sqrt(sum / diff.size());
  }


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
    double m_atol = -1, m_rtol = 0;     // scaled error norm if m_atol >= 0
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

    // use the scaled error norm with absolute and relative tolerance (then tol = 1 in SolveODE_Adaptive)
    void setScaledNorm (double atol, double rtol) { m_atol = atol; m_rtol = rtol; }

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
      m_diff *= tau;
      double errest = ErrorNorm(m_diff, y, m_atol, m_rtol);     // y is still the old value

      for (int j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
      return errest;
    }

    // a TimeStepper step without the estimate
    void doStep(double tau, VectorView<double> y) override { doStepWithError(tau, y); }
  };


  // Pair of two independent time-steppers (for implicit methods, e.g. implicit Euler and Radau IIA):
  // method1 has order p and is only used for the error estimate, method2 is more accurate and we continue with it.
  //     errest = || y2 - y1 ||
  // Both steps are made on copies of y: if one of them throws (Newton did not converge), y is untouched and
  // the exception goes on to SolveODE_Adaptive, which then tries a smaller step.
  class EmbeddedPair : public EmbeddedTimeStepper
  {
    std::shared_ptr<TimeStepper> m_method1, m_method2;
    int m_order;
    Vector<> m_y1, m_y2;
    double m_atol = -1, m_rtol = 0;
  public:
    EmbeddedPair(std::shared_ptr<NonlinearFunction> rhs,
                 std::shared_ptr<TimeStepper> method1, std::shared_ptr<TimeStepper> method2, int order)
    : EmbeddedTimeStepper(rhs), m_method1(method1), m_method2(method2), m_order(order),
      m_y1(rhs->dimX()), m_y2(rhs->dimX()) {}

    int order() const override { return m_order; }

    void setScaledNorm (double atol, double rtol) { m_atol = atol; m_rtol = rtol; }

    double doStepWithError(double tau, VectorView<double> y) override
    {
      m_y1 = y;
      m_y2 = y;
      m_method1->doStep(tau, m_y1);
      m_method2->doStep(tau, m_y2);
      m_y1 -= m_y2;                                  // difference of the two solutions
      double errest = ErrorNorm(m_y1, y, m_atol, m_rtol);   // y is still the old value
      y = m_y2;
      return errest;
    }

    void doStep(double tau, VectorView<double> y) override { doStepWithError(tau, y); }
  };


  // numbers of accepted and rejected steps: the main measure of efficiency
  struct AdaptiveStatistics
  {
    int accepted = 0;
    int rejected = 0;          // includes the steps rejected because Newton did not converge
    int newtonFailed = 0;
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

    while (tend - t > 1e-13 * tend)           // (not "t < tend": the last step ends at tend up to round-off)
    {
      double h = std::min(tau, tend - t);     // do not step beyond tend
      y1 = y;
      double errest;
      try
      {
        errest = stepper.doStepWithError(h, y1);
      }
      catch (std::exception & e)              // Newton did not converge: smaller step, y is untouched
      {
        stat.rejected++;
        stat.newtonFailed++;
        tau = 0.5 * h;
        if (tau < 1e-14) throw std::runtime_error("SolveODE_Adaptive: time-step too small");
        continue;
      }

      // new step from errest ~ h^(p+1): aim at errest = 0.5 * tau_new * tol, change limited to [0.2, 5]
      double factor = (errest > 0) ? std::pow(0.5 * h * tol / errest, 1.0 / p) : 5.0;
      factor = std::min(5.0, std::max(0.2, factor));

      if (errest <= h * tol)
      {
        t += h;                                // accept the step, continue with the more accurate solution
        y = y1;
        stat.accepted++;
        if (callback) callback(t, y);
        tau = std::max(h * factor, tau < h ? tau : 0.0);   // a step shortened to reach tend does not shrink tau
      }
      else
      {
        stat.rejected++;                       // reject: y stays, repeat with a smaller step
        tau = h * factor;
        if (tau < 1e-14) throw std::runtime_error("SolveODE_Adaptive: time-step too small");
      }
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
