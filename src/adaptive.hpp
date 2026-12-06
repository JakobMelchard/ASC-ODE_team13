#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>

#include "timestepper.hpp"


namespace ASC_ode
{
  // A time-stepper that also estimates its local error, so the step size can be adapted.
  class EmbeddedTimeStepper : public TimeStepper
  {
  public:
    using TimeStepper::TimeStepper;

    // advances y by tau and returns the scaled local error estimate
    virtual double doStepWithError (double tau, VectorView<double> y) = 0;
    // order p of the lower-order solution used for the error estimate
    virtual int order() const = 0;

    void doStep (double tau, VectorView<double> y) override
    {
      doStepWithError(tau, y);
    }

    void setTolerances (double atol, double rtol)
    {
      m_atol = atol;
      m_rtol = rtol;
    }

  protected:
    double m_atol = 0.0;
    double m_rtol = 1.0;

    // scaled norm from the book: compare with 1, not with tau*tol
    double scaledError (VectorView<double> diff, VectorView<double> y) const
    {
      double sum = 0;
      for (size_t k = 0; k < diff.size(); k++)
        {
          double scale = m_atol + m_rtol*std::abs(y(k));
          sum += std::pow(diff(k)/scale, 2);
        }
      return std::sqrt(sum/diff.size());
    }
  };


  struct AdaptiveStats
  {
    long long accepted = 0;
    long long rejected = 0;
  };


  // Adaptive step-size control for y' = f(y). The step is accepted if the scaled
  // error is at most 1. A failed Newton iteration rejects the step as well.
  inline AdaptiveStats SolveODE_Adaptive (EmbeddedTimeStepper & stepper, double tend,
    double tau, double atol, double rtol, VectorView<double> y,
    std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    if (tau <= 0)
      throw std::invalid_argument("initial step size must be positive");
    if (atol <= 0 || rtol <= 0)
      throw std::invalid_argument("tolerances must be positive");

    stepper.setTolerances(atol, rtol);
    AdaptiveStats stats;
    Vector<> yold(y.size());
    double t = 0;

    while (t < tend)
      {
        double h = std::min(tau, tend - t);
        yold = y;

        double err;
        try
          {
            err = stepper.doStepWithError(h, y);
          }
        catch (const std::exception &)
          {
            y = yold;
            tau = 0.5*h;
            stats.rejected++;
            if (tau < 1e-15*tend)
              throw std::runtime_error("adaptive step size underflow");
            continue;
          }

        double fac = 0.9*std::pow(1.0/std::max(err, 1e-16), 1.0/(stepper.order()+1));

        if (std::isfinite(err) && err <= 1)
          {
            t += h;
            stats.accepted++;
            if (callback)
              callback(t, y);
            tau = std::clamp(fac, 0.2, 5.0)*h;
          }
        else
          {
            y = yold;
            tau = std::max(0.2, fac)*h;
            stats.rejected++;
            if (tau < 1e-15*tend)
              throw std::runtime_error("adaptive step size underflow");
          }
      }

    return stats;
  }


  // same with one tolerance for both absolute and relative error
  inline AdaptiveStats SolveODE_Adaptive (EmbeddedTimeStepper & stepper, double tend,
    double tau, double tol, VectorView<double> y,
    std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    return SolveODE_Adaptive(stepper, tend, tau, tol, tol, y, callback);
  }


  // Embedded pair from two independent time-steppers. The fine method advances
  // the solution, the difference to the coarse method estimates the error.
  class TwoMethodStepper : public EmbeddedTimeStepper
  {
    std::shared_ptr<TimeStepper> m_coarse, m_fine;
    int m_order;
    Vector<> m_yc, m_yf, m_diff;
  public:
    TwoMethodStepper (std::shared_ptr<NonlinearFunction> rhs,
      std::shared_ptr<TimeStepper> coarse, std::shared_ptr<TimeStepper> fine, int order)
    : EmbeddedTimeStepper(rhs), m_coarse(coarse), m_fine(fine), m_order(order),
      m_yc(rhs->dimX()), m_yf(rhs->dimX()), m_diff(rhs->dimX()) {}

    double doStepWithError (double tau, VectorView<double> y) override
    {
      m_yc = y;
      m_yf = y;
      m_coarse->doStep(tau, m_yc);
      m_fine->doStep(tau, m_yf);
      m_diff = m_yf - m_yc;
      y = m_yf;
      return scaledError(m_diff, m_yf);
    }

    int order() const override { return m_order; }
  };


  // Explicit Runge-Kutta method with two weight vectors b and bhat sharing the
  // stages. b is the more accurate solution, bhat is used for the error estimate.
  class EmbeddedExplicitRungeKutta : public EmbeddedTimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_bhat, m_c;
    size_t m_stages, m_n;
    int m_order;
    Vector<> m_k, m_ytmp, m_ynew, m_yhat, m_diff;
  public:
    EmbeddedExplicitRungeKutta (std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<> & a, const Vector<> & b, const Vector<> & bhat,
      const Vector<> & c, int order)
    : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_bhat(bhat), m_c(c),
      m_stages(c.size()), m_n(rhs->dimX()), m_order(order),
      m_k(m_stages*m_n), m_ytmp(m_n), m_ynew(m_n), m_yhat(m_n), m_diff(m_n) {}

    double doStepWithError (double tau, VectorView<double> y) override
    {
      for (size_t j = 0; j < m_stages; j++)
        {
          m_ytmp = y;
          for (size_t l = 0; l < j; l++)
            m_ytmp += tau*m_a(j,l)*m_k.range(l*m_n, (l+1)*m_n);
          m_rhs->evaluate(m_ytmp, m_k.range(j*m_n, (j+1)*m_n));
        }

      m_ynew = y;
      m_yhat = y;
      for (size_t j = 0; j < m_stages; j++)
        {
          m_ynew += tau*m_b(j)*m_k.range(j*m_n, (j+1)*m_n);
          m_yhat += tau*m_bhat(j)*m_k.range(j*m_n, (j+1)*m_n);
        }

      m_diff = m_ynew - m_yhat;
      y = m_ynew;
      return scaledError(m_diff, m_ynew);
    }

    int order() const override { return m_order; }
  };


  // Bogacki-Shampine 3(2): b is order 3, bhat order 2, so p = 2.
  inline std::shared_ptr<EmbeddedExplicitRungeKutta> BogackiShampine (
    std::shared_ptr<NonlinearFunction> rhs)
  {
    Matrix<> a { { 0,         0,      0,      0 },
                 { 1.0/2,     0,      0,      0 },
                 { 0,         3.0/4,  0,      0 },
                 { 2.0/9,     1.0/3,  4.0/9,  0 } };
    Vector<> b    { 2.0/9, 1.0/3, 4.0/9, 0 };
    Vector<> bhat { 7.0/24, 1.0/4, 1.0/3, 1.0/8 };
    Vector<> c    { 0, 1.0/2, 3.0/4, 1 };
    return std::make_shared<EmbeddedExplicitRungeKutta>(rhs, a, b, bhat, c, 2);
  }
}

#endif // ADAPTIVE_HPP
