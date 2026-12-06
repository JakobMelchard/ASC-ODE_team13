#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <adaptive.hpp>
#include <implicitRK.hpp>


using namespace ASC_ode;


bool ok = true;
void check (bool condition, const std::string & message)
{
  std::cout << (condition ? "  ok: " : "  FAIL: ") << message << "\n";
  ok = ok && condition;
}


std::string sci (double x)
{
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.2e", x);
  return buf;
}


// y' = -y, y(0) = 1
class LinearDecay : public NonlinearFunction
{
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = -x(0);
  }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df(0,0) = -1;
  }
};


// Arenstorf orbit in the co-rotating earth-moon frame, as a first-order system
class Arenstorf : public NonlinearFunction
{
public:
  size_t dimX() const override { return 4; }
  size_t dimF() const override { return 4; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    const double mu = 0.012277471;
    const double muhat = 1 - mu;
    double r1 = x(0) + mu;
    double r2 = x(0) - muhat;
    double N1 = std::pow(r1*r1 + x(1)*x(1), 1.5);
    double N2 = std::pow(r2*r2 + x(1)*x(1), 1.5);

    f(0) = x(2);
    f(1) = x(3);
    f(2) = x(0) + 2*x(3) - muhat*r1/N1 - mu*r2/N2;
    f(3) = x(1) - 2*x(2) - muhat*x(1)/N1 - mu*x(1)/N2;
  }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    // only used with explicit methods in this test
    df = 0.0;
  }
};


// Oregonator, a stiff reaction model with five concentrations
class Oregonator : public NonlinearFunction
{
  static constexpr double k1 = 1.34;
  static constexpr double k2 = 1.6e9;
  static constexpr double k3 = 8.0e3;
  static constexpr double k4 = 4.0e7;
  static constexpr double k5 = 1.0;
public:
  size_t dimX() const override { return 5; }
  size_t dimF() const override { return 5; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    double c1 = x(0), c2 = x(1), c3 = x(2), c4 = x(3), c5 = x(4);
    (void)c4;
    f(0) = -k1*c1*c2 - k3*c1*c3 + k4*c3*c3;
    f(1) = -k1*c1*c2 - k2*c2*c3 + k5*c5;
    f(2) =  k1*c1*c2 - k2*c2*c3 + k3*c1*c3 - 2*k4*c3*c3;
    f(3) =  k1*c1*c2 + 2*k2*c2*c3 + k4*c3*c3;
    f(4) =  k3*c1*c3 - k5*c5;
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    double c1 = x(0), c2 = x(1), c3 = x(2), c5 = x(4);
    df = 0.0;
    df(0,0) = -k1*c2 - k3*c3;
    df(0,1) = -k1*c1;
    df(0,2) = -k3*c1 + 2*k4*c3;

    df(1,0) = -k1*c2;
    df(1,1) = -k1*c1 - k2*c3;
    df(1,2) = -k2*c2;
    df(1,4) = k5;

    df(2,0) = k1*c2 + k3*c3;
    df(2,1) = -k1*c1 - k2*c3;
    df(2,2) = -k2*c2 + k3*c1 - 4*k4*c3;

    df(3,0) = k1*c2;
    df(3,1) = k1*c1 + 2*k2*c3;
    df(3,2) = 2*k2*c2 + 2*k4*c3;

    df(4,0) = k3*c3;
    df(4,2) = k3*c1;
    df(4,4) = -k5;
  }
};


// order from constant-step convergence, using the first refinement below threshold
double measuredOrder (std::shared_ptr<NonlinearFunction> rhs,
  const Matrix<> & a, const Vector<> & b, const Vector<> & c, double threshold)
{
  std::vector<double> errors;
  for (int steps = 20; steps <= 10240; steps *= 2)
    {
      ExplicitRungeKutta stepper(rhs, a, b, c);
      Vector<> y { 1.0 };
      double tau = 1.0/steps;
      for (int i = 0; i < steps; i++)
        stepper.doStep(tau, y);
      errors.push_back(std::abs(y(0) - std::exp(-1.0)));
    }

  size_t i = 1;
  while (i + 1 < errors.size() && errors[i] > threshold)
    i++;
  return std::log2(errors[i-1]/errors[i]);
}


int main()
{
  auto decay = std::make_shared<LinearDecay>();

  // Bogacki-Shampine weights: b is order 3, bhat is order 2
  Matrix<> bs_a { { 0,       0,      0,      0 },
                  { 1.0/2,   0,      0,      0 },
                  { 0,       3.0/4,  0,      0 },
                  { 2.0/9,   1.0/3,  4.0/9,  0 } };
  Vector<> bs_b    { 2.0/9, 1.0/3, 4.0/9, 0 };
  Vector<> bs_bhat { 7.0/24, 1.0/4, 1.0/3, 1.0/8 };
  Vector<> bs_c    { 0, 1.0/2, 3.0/4, 1 };

  std::cout << "Exercise 2: Bogacki-Shampine orders at constant step size\n";
  double p_b = measuredOrder(decay, bs_a, bs_b, bs_c, 1e-5);
  double p_bhat = measuredOrder(decay, bs_a, bs_bhat, bs_c, 1e-5);
  check(std::abs(p_b - 3) < 0.25, "b: order " + sci(p_b) + ", expected 3");
  check(std::abs(p_bhat - 2) < 0.25, "bhat: order " + sci(p_bhat) + ", expected 2");

  std::cout << "Exercise 3: end-time error decreases with tol\n";
  std::vector<double> tols { 1e-3, 1e-4, 1e-5, 1e-6 };
  std::vector<double> errs;
  for (double tol : tols)
    {
      auto stepper = BogackiShampine(decay);
      Vector<> y { 1.0 };
      auto stats = SolveODE_Adaptive(*stepper, 1.0, 0.1, tol, y);
      double err = std::abs(y(0) - std::exp(-1.0));
      errs.push_back(err);
      std::cout << "  tol " << sci(tol) << ": error " << sci(err)
                << ", accepted " << stats.accepted << ", rejected " << stats.rejected << "\n";
    }
  double slope = std::log(errs.back()/errs.front())/std::log(tols.back()/tols.front());
  check(slope > 0.7 && slope < 1.3, "tol scaling exponent " + sci(slope) + ", expected about 1");

  std::cout << "Exercises 1, 4: Arenstorf orbit\n";
  auto arenstorf = std::make_shared<Arenstorf>();
  Vector<> y0 { 0.994, 0.0, 0.0, -2.0015851063790825 };
  const double period = 17.0652166;
  const double km = 1.0/384400.0;

  Vector<> y = y0;
  std::ofstream orbit("output_arenstorf.csv");
  orbit << "t,x1,x2,v1,v2\n";
  auto bs = BogackiShampine(arenstorf);
  auto stats_orbit = SolveODE_Adaptive(*bs, period, 0.01, 1e-9, y,
    [&](double t, VectorView<double> yy)
    {
      orbit << t << ',' << yy(0) << ',' << yy(1) << ',' << yy(2) << ',' << yy(3) << '\n';
    });
  double err_pos = std::hypot(y(0)-y0(0), y(1)-y0(1));
  double err_state = norm(y - y0);
  std::cout << "  adaptive: " << stats_orbit.accepted << " accepted, "
            << stats_orbit.rejected << " rejected, position error " << sci(err_pos)
            << " (" << err_pos*384400 << " km), state error " << sci(err_state) << "\n";
  check(err_pos < km, "Arenstorf position error " + sci(err_pos) + " below 1 km");

  // classical RK4 with constant step size for the same position accuracy
  Matrix<> rk4_a { { 0,     0,     0,     0 },
                   { 1.0/2, 0,     0,     0 },
                   { 0,     1.0/2, 0,     0 },
                   { 0,     0,     1,     0 } };
  Vector<> rk4_b { 1.0/6, 1.0/3, 1.0/3, 1.0/6 };
  Vector<> rk4_c { 0, 1.0/2, 1.0/2, 1 };
  int rk4_steps = 0;
  for (int steps = 1000; steps <= 262144; steps *= 2)
    {
      ExplicitRungeKutta stepper(arenstorf, rk4_a, rk4_b, rk4_c);
      Vector<> yk4 = y0;
      double tau = period/steps;
      for (int i = 0; i < steps; i++)
        stepper.doStep(tau, yk4);
      if (std::hypot(yk4(0)-y0(0), yk4(1)-y0(1)) < km)
        {
          rk4_steps = steps;
          break;
        }
    }
  std::cout << "  RK4 constant step: " << rk4_steps << " steps\n";
  check(rk4_steps > 0, "RK4 reaches 1 km");

  std::cout << "Exercise 5: Oregonator\n";
  auto oregonator = std::make_shared<Oregonator>();
  Vector<> c0 { 0.05, 1e-4, 1e-10, 0.1, 1e-4 };
  double tend_chem = 300.0;
  double atol_chem = 1e-12;
  double rtol_chem = 1e-6;

  Vector<> ce = c0;
  std::ofstream oregonator_explicit("output_oregonator_explicit.csv");
  oregonator_explicit << "t,tau,c1,c2,c3,c4,c5\n";
  int sample = 0;
  double last_t = 0;
  auto bs_chem = BogackiShampine(oregonator);
  auto stats_explicit = SolveODE_Adaptive(*bs_chem, tend_chem, 1e-6,
    atol_chem, rtol_chem, ce,
    [&](double t, VectorView<double> yy)
    {
      double tau = t - last_t;
      last_t = t;
      if (sample++ % 500 == 0)
        oregonator_explicit << t << ',' << tau << ',' << yy(0) << ',' << yy(1)
                             << ',' << yy(2) << ',' << yy(3) << ',' << yy(4) << '\n';
    });

  Vector<> ci = c0;
  std::ofstream oregonator_implicit("output_oregonator_implicit.csv");
  oregonator_implicit << "t,tau,c1,c2,c3,c4,c5\n";
  double last_t_implicit = 0;
  auto implicit_euler = std::make_shared<ImplicitEuler>(oregonator);
  Matrix<> radau_a { { 5.0/12, -1.0/12 }, { 3.0/4, 1.0/4 } };
  Vector<> radau_b { 3.0/4, 1.0/4 };
  Vector<> radau_c { 1.0/3, 1.0 };
  auto radau = std::make_shared<ImplicitRungeKutta>(oregonator, radau_a, radau_b, radau_c);
  TwoMethodStepper implicit_pair(oregonator, implicit_euler, radau, 1);
  auto stats_implicit = SolveODE_Adaptive(implicit_pair, tend_chem, 1e-4,
    atol_chem, rtol_chem, ci,
    [&](double t, VectorView<double> yy)
    {
      oregonator_implicit << t << ',' << t - last_t_implicit << ',' << yy(0)
                          << ',' << yy(1) << ',' << yy(2) << ',' << yy(3) << ',' << yy(4) << '\n';
      last_t_implicit = t;
    });

  std::cout << "  interval [0, " << tend_chem << "], atol " << sci(atol_chem)
            << ", rtol " << sci(rtol_chem) << "\n";
  std::cout << "  explicit: " << stats_explicit.accepted << " accepted, "
            << stats_explicit.rejected << " rejected\n";
  std::cout << "  implicit: " << stats_implicit.accepted << " accepted, "
            << stats_implicit.rejected << " rejected\n";
  check(stats_explicit.accepted > 100*stats_implicit.accepted,
        "explicit needs at least 100 times the implicit step count");
  check(std::isfinite(ce(0)) && ce(0) > 0 && std::isfinite(ci(0)) && ci(0) > 0,
        "both Oregonator solutions stay finite and positive");

  return ok ? 0 : 1;
}
