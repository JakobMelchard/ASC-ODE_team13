#ifndef TIMERSTEPPER_HPP
#define TIMERSTEPPER_HPP

#include <functional>
#include <exception>

#include "Newton.hpp"


namespace ASC_ode
{

  // base class of all time-stepping methods for y' = rhs(y)
  class TimeStepper
  {
  protected:
    std::shared_ptr<NonlinearFunction> m_rhs;
  public:
    TimeStepper(std::shared_ptr<NonlinearFunction> rhs) : m_rhs(rhs) {}
    virtual ~TimeStepper() = default;
    // advances y by one time-step tau
    virtual void doStep(double tau, VectorView<double> y) = 0;
  };

  // y_{n+1} = y_n + tau f(y_n)
  class ExplicitEuler : public TimeStepper
  {
    Vector<> m_vecf;   // allocated once, not in every step
  public:
    ExplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_vecf(rhs->dimF()) {}
    void doStep(double tau, VectorView<double> y) override
    {
      this->m_rhs->evaluate(y, m_vecf);
      y += tau * m_vecf;
    }
  };

  // Runge-Kutta method for a Butcher tableau (a, b, c) with strictly lower triangular a.
  // The stages k_j = f(y + tau sum_{l<j} a_jl k_l) are computed one after the other.
  // c is not needed for an autonomous ODE, it is kept to match ImplicitRungeKutta.
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;
    size_t m_stages, m_n;
    Vector<> m_k, m_ytmp;
  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<> &a, const Vector<> &b, const Vector<> &c)
    : TimeStepper(rhs), m_a(a), m_b(b), m_c(c),
      m_stages(c.size()), m_n(rhs->dimX()), m_k(m_stages*m_n), m_ytmp(m_n) {}

    void doStep(double tau, VectorView<double> y) override
    {
      for (size_t j = 0; j < m_stages; j++)
      {
        m_ytmp = y;
        for (size_t l = 0; l < j; l++)
          m_ytmp += tau * m_a(j,l) * m_k.range(l*m_n, (l+1)*m_n);
        m_rhs->evaluate(m_ytmp, m_k.range(j*m_n, (j+1)*m_n));
      }
      for (size_t j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
    }
  };

  // solves y - y_n - tau f(y) = 0 with Newton's method. The equation is built once
  // by the function algebra, y_n and tau are updated in every step.
  class ImplicitEuler : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_tau;
    std::shared_ptr<ConstantFunction> m_yold;
  public:
    ImplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)) 
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
      m_equ = ynew - m_yold - m_tau * m_rhs;
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_yold->set(y);
      m_tau->set(tau);
      NewtonSolver(m_equ, y);
    }
  };

  // solves y - y_n - tau/2 (f(y_n) + f(y)) = 0. Like the implicit Euler method,
  // the equation is built once, and y_n, f(y_n) and tau are updated per step.
  class CrankNicolson : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_tau;
    std::shared_ptr<ConstantFunction> m_yold;
    std::shared_ptr<ConstantFunction> m_fold;
    Vector<> m_vecf;
  public:
    CrankNicolson(std::shared_ptr<NonlinearFunction> rhs)
    : TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)), m_vecf(rhs->dimF())
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
      m_fold = std::make_shared<ConstantFunction>(rhs->dimF());
      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
      m_equ = ynew - m_yold - m_tau * (0.5 * (m_fold + m_rhs));
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_yold->set(y);
      m_rhs->evaluate(y, m_vecf);
      m_fold->set(m_vecf);
      m_tau->set(tau);
      NewtonSolver(m_equ, y);
    }
  };


  

}


#endif
