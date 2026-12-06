#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <autodiff.hpp>
#include <legendre.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// y'' = -y as first order system, solution (cos t, -sin t)
class MassSpring : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -x(0);
  }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -1;
  }
};


std::string sci (double x)
{
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.2e", x);
  return buf;
}

bool ok = true;
void check (bool condition, const std::string& message)
{
  std::cout << (condition ? "  ok: " : "  FAIL: ") << message << "\n";
  ok = ok && condition;
}


// largest difference between the tableau from computeABfromC(c) and the tabulated (a, b)
double tableauError (const Vector<>& c, const Matrix<>& a, const Vector<>& b)
{
  auto [ac, bc] = computeABfromC(c);
  double err = 0;
  for (size_t i = 0; i < c.size(); i++)
  {
    err = std::max(err, std::abs(bc(i) - b(i)));
    for (size_t j = 0; j < c.size(); j++)
      err = std::max(err, std::abs(ac(i,j) - a(i,j)));
  }
  return err;
}


// Gauss points on [0,1]: roots of P_s by Newton's method, P_s' by AutoDiff
Vector<> gaussPoints (int s)
{
  Vector<> c(s);
  std::vector<AutoDiff<1>> P;
  for (int j = 0; j < s; j++)
  {
    double x = std::cos(M_PI * (j + 0.75) / (s + 0.5));
    for (int it = 0; it < 50; it++)
    {
      LegendrePolynomials(s, AutoDiff<1>(Variable<0>(x)), P);
      double dx = P[s].value() / P[s].deriv()[0];
      x -= dx;
      if (std::abs(dx) < 1e-15) break;
    }
    c(j) = 0.5 * (1 - x);   // map from [-1,1] to [0,1], ascending like GaussLegendre
  }
  return c;
}


struct Method
{
  std::string name;
  Matrix<> a;
  Vector<> b, c;
  bool expl;
};

Method collocation (std::string name, int s, bool radau)
{
  Vector<> c(s), w(s);
  if (radau) GaussRadau(c, w); else GaussLegendre(c, w);
  auto [a, b] = computeABfromC(c);
  return { name, a, b, c, false };
}


int main()
{
  const double r3 = std::sqrt(3.0), r6 = std::sqrt(6.0), r15 = std::sqrt(15.0);

  std::cout << "Exercise 2: Butcher tableaus from computeABfromC\n";
  Matrix<> radau2a { { 5./12, -1./12 }, { 3./4, 1./4 } };
  Matrix<> gauss3a { { 5./36, 2./9 - r15/15, 5./36 - r15/30 },
                     { 5./36 + r15/24, 2./9, 5./36 - r15/24 },
                     { 5./36 + r15/30, 2./9 + r15/15, 5./36 } };
  Matrix<> radau3a { { (88 - 7*r6)/360, (296 - 169*r6)/1800, (-2 + 3*r6)/225 },
                     { (296 + 169*r6)/1800, (88 + 7*r6)/360, (-2 - 3*r6)/225 },
                     { (16 - r6)/36, (16 + r6)/36, 1./9 } };
  double e;
  e = tableauError(Gauss2c, Gauss2a, Gauss2b);
  check(e < 1e-13, "Gauss-Legendre 2, difference " + sci(e));
  e = tableauError(Vector<>{ 1./3, 1 }, radau2a, Vector<>{ 3./4, 1./4 });
  check(e < 1e-13, "Radau IIA 2, difference " + sci(e));
  e = tableauError(Gauss3c, gauss3a, Vector<>{ 5./18, 4./9, 5./18 });
  check(e < 1e-13, "Gauss-Legendre 3, difference " + sci(e));
  e = tableauError(Vector<>{ (4 - r6)/10, (4 + r6)/10, 1 }, radau3a,
                   Vector<>{ (16 - r6)/36, (16 + r6)/36, 1./9 });
  check(e < 1e-13, "Radau IIA 3, difference " + sci(e));

  std::cout << "Exercise 4: Gauss points by Newton with AutoDiff\n";
  for (int s = 1; s <= 8; s++)
  {
    Vector<> c = gaussPoints(s), c_nr(s), w(s);
    GaussLegendre(c_nr, w);
    double err = 0;
    for (int j = 0; j < s; j++)
      err = std::max(err, std::abs(c(j) - c_nr(j)));
    check(err < 1e-14, "s = " + std::to_string(s) + ", difference to GaussLegendre " + sci(err));
  }

  std::cout << "Exercises 1, 3, 5: convergence for y'' = -y on [0, 10]\n";
  std::vector<Method> methods = {
    { "RK2", Matrix<>{ { 0, 0 }, { 0.5, 0 } }, Vector<>{ 0, 1 }, Vector<>{ 0, 0.5 }, true },
    { "RK4", Matrix<>{ { 0, 0, 0, 0 }, { 0.5, 0, 0, 0 }, { 0, 0.5, 0, 0 }, { 0, 0, 1, 0 } },
      Vector<>{ 1./6, 1./3, 1./3, 1./6 }, Vector<>{ 0, 0.5, 0.5, 1 }, true },
    collocation("Gauss s=1", 1, false),
    collocation("Gauss s=2", 2, false),
    collocation("Gauss s=3", 3, false),
    collocation("Radau s=1", 1, true),
    collocation("Radau s=2", 2, true),
    collocation("Radau s=3", 3, true),
  };
  const int expected[] = { 2, 4, 2, 4, 6, 1, 3, 5 };

  auto rhs = std::make_shared<MassSpring>();
  const double tend = 10;
  std::ofstream csv("output_rk.csv");
  csv << "method,steps,tau,error\n";
  for (size_t m = 0; m < methods.size(); m++)
  {
    auto& [name, a, b, c, expl] = methods[m];
    std::vector<double> errors;
    for (int steps = 10; steps <= 40960; steps *= 2)
    {
      std::shared_ptr<TimeStepper> stepper;
      if (expl) stepper = std::make_shared<ExplicitRungeKutta>(rhs, a, b, c);
      else stepper = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
      Vector<> y = { 1, 0 };
      double tau = tend / steps;
      for (int i = 0; i < steps; i++)
        stepper->doStep(tau, y);
      double err = std::max(std::abs(y(0) - std::cos(tend)), std::abs(y(1) + std::sin(tend)));
      csv << name << ',' << steps << ',' << tau << ',' << err << '\n';
      errors.push_back(err);
    }
    // order from the first refinement with error below 1e-3, far above round-off
    size_t i = 1;
    while (i + 1 < errors.size() && errors[i] > 1e-3) i++;
    double order = std::log2(errors[i-1] / errors[i]);
    check(std::abs(order - expected[m]) < 0.3,
          name + ": order " + sci(order) + ", expected " + std::to_string(expected[m]));
  }

  return ok ? 0 : 1;
}
