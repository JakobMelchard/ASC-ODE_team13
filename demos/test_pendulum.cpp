#include <cmath>
#include <iostream>

#include <autodiff.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;


// pendulum alpha'' = -g/l sin(alpha) as first order system for x = (alpha, alpha').
// The right-hand side is written once in T_evaluate: with T = double it gives f,
// with T = AutoDiff<2> it gives f and the Jacobian.
class PendulumAD : public NonlinearFunction
{
  double m_length;
  double m_gravity;
public:
  PendulumAD(double length, double gravity = 9.81) : m_length(length), m_gravity(gravity) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<2>> x_ad(2);
    Vector<AutoDiff<2>> f_ad(2);
    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    T_evaluate<AutoDiff<2>>(x_ad, f_ad);
    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 2; j++)
        df(i, j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate (VectorView<T> x, VectorView<T> f) const
  {
    f(0) = x(1);
    f(1) = -m_gravity / m_length * sin(x(0));
  }
};


// checks the AutoDiff Jacobian against the exact one, then integrates one
// second with Crank-Nicolson (Newton uses the Jacobian) and checks the energy
int main()
{
  double length = 1, gravity = 9.81;
  auto rhs = std::make_shared<PendulumAD>(length, gravity);

  Vector<> y = { 1.0, 0.5 };
  Matrix<> df(2, 2);
  rhs->evaluateDeriv(y, df);
  double jac_err = std::abs(df(0,0)) + std::abs(df(0,1) - 1) + std::abs(df(1,1))
                 + std::abs(df(1,0) + gravity / length * std::cos(y(0)));
  std::cout << "Jacobian error: " << jac_err << std::endl;

  auto energy = [&](VectorView<double> y)
  { return 0.5 * y(1) * y(1) - gravity / length * std::cos(y(0)); };
  double e0 = energy(y);
  CrankNicolson stepper(rhs);
  for (int i = 0; i < 1000; i++)
    stepper.doStep(1e-3, y);
  double energy_err = std::abs(energy(y) - e0) / std::abs(e0);
  std::cout << "alpha(1) = " << y(0) << ", alpha'(1) = " << y(1)
            << ", relative energy change: " << energy_err << std::endl;

  return (jac_err < 1e-14 && energy_err < 1e-5) ? 0 : 1;
}
