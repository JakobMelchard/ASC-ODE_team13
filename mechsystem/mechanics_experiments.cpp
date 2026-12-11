#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numbers>

#include <timestepper.hpp>

#include "mass_spring.hpp"
#include "Newmark.hpp"

constexpr double gravity = 9.81;
constexpr double theta0 = 0.8;

class Pendulum : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> y, VectorView<double> f) const override
  {
    f(0) = y(1);
    f(1) = -gravity*std::sin(y(0));
  }

  void evaluateDeriv(VectorView<double> y, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1;
    df(1, 0) = -gravity*std::cos(y(0));
  }
};

class AngularAcceleration : public NonlinearFunction
{
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }

  void evaluate(VectorView<double> x, VectorView<double> a) const override
  {
    a(0) = -gravity*std::sin(x(0));
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df(0, 0) = -gravity*std::cos(x(0));
  }
};

double pendulumPeriod()
{
  // Composite Simpson rule for the complete elliptic integral K(sin(theta0/2)).
  constexpr int intervals = 100;
  const double h = std::numbers::pi/(2*intervals);
  const double k = std::sin(theta0/2);
  double sum = 0;
  for (int i = 0; i <= intervals; ++i)
    {
      const double s = k*std::sin(i*h);
      const int weight = i == 0 || i == intervals ? 1 : (i % 2 ? 4 : 2);
      sum += weight/std::sqrt(1-s*s);
    }
  return 4*h*sum/(3*std::sqrt(gravity));
}

void pendulumEnergy(double period)
{
  const auto energy = [](VectorView<double> y) {
    return 0.5*y(1)*y(1) + gravity*(1-std::cos(y(0)));
  };
  auto rhs = std::make_shared<Pendulum>();
  auto acceleration = std::make_shared<AngularAcceleration>();
  ExplicitEuler explicitEuler(rhs);
  ImplicitEuler implicitEuler(rhs);
  CrankNicolson crankNicolson(rhs);
  std::array<Vector<>,4> states{Vector<>{theta0, 0}, Vector<>{theta0, 0},
                                Vector<>{theta0, 0}, Vector<>{theta0, 0}};
  const double initialEnergy = energy(states[0]), dt = period/200;
  std::ofstream out("output_mechanics_energy.csv");
  out << "periods,explicit_euler,implicit_euler,crank_nicolson,verlet\n";
  out << std::setprecision(16);
  std::array<double,4> maxDeviation{};
  for (int sample = 0; sample <= 10000; ++sample)
    {
      out << sample/10.0;
      for (size_t j = 0; j < states.size(); ++j)
        {
          const double ratio = energy(states[j])/initialEnergy;
          out << ',' << ratio;
          maxDeviation[j] = std::max(maxDeviation[j], std::abs(ratio-1));
        }
      out << '\n';
      if (sample == 10000)
        break;
      for (int i = 0; i < 20; ++i)
        {
          explicitEuler.doStep(dt, states[0]);
          implicitEuler.doStep(dt, states[1]);
          crankNicolson.doStep(dt, states[2]);
        }
      SolveODE_Verlet(20*dt, 20, states[3].range(0, 1), states[3].range(1, 2), acceleration);
    }

  std::cout << "Pendulum energy ratios at 1000 periods:";
  for (const auto & state : states)
    std::cout << ' ' << energy(state)/initialEnergy;
  std::cout << "\nMaximum sampled relative energy deviations:";
  for (double deviation : maxDeviation)
    std::cout << ' ' << deviation;
  std::cout << '\n';
}

void constrainedPendulum(double period)
{
  MassSpringSystem<2> system;
  system.setGravity({0, -gravity});
  auto origin = system.addFix({{0, 0}});
  auto bob = system.addMass({1, {std::sin(theta0), -std::cos(theta0)}});
  system.addConstraint({1, {origin, bob}});
  auto rhs = std::make_shared<MSS_Function<2>>(system);
  auto mass = std::make_shared<Projector>(3, 0, 2);
  std::ofstream out("output_mechanics_constraints.csv");
  out << "rho,periods,constraint,lambda\n";
  out << std::setprecision(16);
  for (double rho : {1.0, 0.8})
    {
      Vector<> x(3), v(3), a(3), f(3);
      system.getState(x, v, a);
      rhs->initializeAcceleration(x, v, a);
      double maxConstraint = 0, minLambda = x(2), maxLambda = x(2);
      auto record = [&](double t, VectorView<double> q) {
        rhs->evaluate(q, f);
        maxConstraint = std::max(maxConstraint, std::abs(f(2)));
        minLambda = std::min(minLambda, q(2));
        maxLambda = std::max(maxLambda, q(2));
        out << rho << ',' << t/period << ',' << f(2) << ',' << q(2) << '\n';
      };
      record(0, x);
      SolveODE_Alpha(3*period, 300, rho, x, v, a, rhs, mass, record);
      std::cout << "Constrained pendulum rho=" << rho << ", max |c|=" << maxConstraint
                << ", lambda range=[" << minLambda << ", " << maxLambda << "]\n";
    }
}

void verletChain()
{
  constexpr int count = 8;
  constexpr double stiffness = 100;
  MassSpringSystem<1> chain;
  auto previous = chain.addFix({{0}});
  Vector<> mode(count);
  for (int i = 0; i < count; ++i)
    {
      auto point = chain.addMass({1, {0}});
      chain.addSpring({0, stiffness, {previous, point}});
      previous = point;
      mode(i) = std::sin((i+1)*count*std::numbers::pi/(count+1));
    }
  chain.addSpring({0, stiffness, {previous, chain.addFix({{0}})}});
  auto rhs = std::make_shared<MSS_Function<1>>(chain);
  const auto bounded = [&](double dt) {
    Vector<> x(mode), v(count);
    v = 0.0;
    double peak = 1;
    constexpr int steps = 400;
    SolveODE_Verlet(steps*dt, steps, x, v, rhs, [&](double, VectorView<double> q) {
      peak = std::max(peak, std::abs(dot(q, mode)/dot(mode, mode)));
    });
    return std::isfinite(peak) && peak <= 1.01;
  };
  double stable = 0.08, unstable = 0.12;
  if (!bounded(stable) || bounded(unstable))
    throw std::runtime_error("Chain search requires a stable and an unstable endpoint");
  while (unstable-stable > 1e-8)
    {
      double midpoint = (stable+unstable)/2;
      if (bounded(midpoint))
        stable = midpoint;
      else
        unstable = midpoint;
    }
  const double omega = 2*std::sqrt(stiffness)*std::sin(count*std::numbers::pi/(2*(count+1)));
  std::cout << "Verlet chain threshold [" << stable << ", " << unstable
            << "], spectral limit " << 2/omega << '\n';
}

void pendulumChains()
{
  for (int links : {2, 4})
    for (bool rigid : {false, true})
      {
        if (links == 4 && !rigid)
          continue;
        MassSpringSystem<2> chain;
        chain.setGravity({0, -gravity});
        auto previous = chain.addFix({{0, 0}});
        for (int i = 1; i <= links; ++i)
          {
            auto bob = chain.addMass({1, {static_cast<double>(i), 0}});
            if (rigid)
              chain.addConstraint({1, {previous, bob}});
            else
              chain.addSpring({1, 400, {previous, bob}});
            previous = bob;
          }
        Vector<> x(chain.stateSize()), v(x.size()), a(x.size());
        chain.getState(x, v, a);
        auto rhs = std::make_shared<MSS_Function<2>>(chain);
        auto mass = std::make_shared<Projector>(x.size(), 0, chain.positionSize());
        rhs->initializeAcceleration(x, v, a);
        double maxLengthError = 0;
        SolveODE_Alpha(5, 1000, 0.8, x, v, a, rhs, mass,
                       [&](double, VectorView<double> q) {
          Vec<2> previous = 0.0;
          for (int i = 0; i < links; ++i)
            {
              Vec<2> bob(q.range(2*i, 2*i+2));
              maxLengthError = std::max(maxLengthError, std::abs(norm(bob-previous)-1));
              previous = bob;
            }
        });
        std::cout << (rigid ? "Rigid" : "Spring") << " chain, links=" << links
                  << ", maximum link length error=" << maxLengthError << '\n';
      }
}

void craneVibration()
{
  MassSpringSystem<2> crane;
  crane.setGravity({0, -gravity});
  auto f0 = crane.addFix({{0, 0}}), f1 = crane.addFix({{-0.7, 0}});
  auto a = crane.addMass({1, {0, 1}});
  auto b = crane.addMass({1, {1, 1}});
  auto c = crane.addMass({2, {2, 1}});
  auto d = crane.addMass({1, {1, 0.4}});
  for (const Spring & beam : std::array{
      Spring{1, 4000, {f0, a}}, Spring{std::hypot(0.7, 1), 4000, {f1, a}},
      Spring{std::sqrt(2.0), 4000, {f0, b}}, Spring{1, 4000, {a, b}},
      Spring{std::hypot(1, 0.6), 4000, {a, d}}, Spring{0.6, 4000, {b, d}},
      Spring{1, 4000, {b, c}}, Spring{std::hypot(1, 0.6), 4000, {d, c}},
      Spring{std::hypot(1, 0.4), 4000, {f0, d}}})
    crane.addSpring(beam);
  Vector<> x(crane.stateSize()), v(x.size()), acc(x.size());
  crane.getState(x, v, acc);
  auto rhs = std::make_shared<MSS_Function<2>>(crane);
  auto mass = std::make_shared<IdentityFunction>(x.size());
  rhs->initializeAcceleration(x, v, acc);
  const size_t tipY = 2*c.nr+1;
  double low = x(tipY), high = low;
  SolveODE_Alpha(3, 1500, 0.8, x, v, acc, rhs, mass,
                 [&](double, VectorView<double> q) {
    low = std::min(low, q(tipY));
    high = std::max(high, q(tipY));
  });
  std::cout << "Crane tip vertical range=[" << low << ", " << high << "]\n";
}

void spinningTop()
{
  MassSpringSystem<3> top;
  top.setGravity({0, 0, -gravity});
  const auto tip = top.addFix({{0, 0, 0}});
  std::array<Connector,3> rim;
  for (size_t i = 0; i < rim.size(); ++i)
    {
      const double phi = 2*std::numbers::pi*i/rim.size();
      const double x = std::cos(phi), y = std::sin(phi);
      rim[i] = top.addMass({1, {x, y, 1}, {-8*y, 8*x, 0}});
      top.addConstraint({std::sqrt(2.0), {tip, rim[i]}});
    }
  for (size_t i = 0; i < rim.size(); ++i)
    top.addConstraint({std::sqrt(3.0), {rim[i], rim[(i+1)%rim.size()]}});
  Vector<> x(top.stateSize()), v(x.size()), a(x.size()), f(x.size());
  top.getState(x, v, a);
  auto rhs = std::make_shared<MSS_Function<3>>(top);
  auto mass = std::make_shared<Projector>(x.size(), 0, top.positionSize());
  rhs->initializeAcceleration(x, v, a);
  double maxConstraint = 0;
  SolveODE_Alpha(5, 2500, 0.8, x, v, a, rhs, mass,
                 [&](double, VectorView<double> q) {
    rhs->evaluate(q, f);
    for (size_t i = top.positionSize(); i < f.size(); ++i)
      maxConstraint = std::max(maxConstraint, std::abs(f(i)));
  });
  double angularMomentum = 0;
  for (size_t i = 0; i < top.positionSize(); i += 3)
    angularMomentum += x(i)*v(i+1) - x(i+1)*v(i);
  std::cout << "Spinning top max |c|=" << maxConstraint << ", Lz after 5 s="
            << angularMomentum << " (initial 24)\n";
}

int main()
{
  std::cout << std::setprecision(10);
  const double period = pendulumPeriod();
  std::cout << "Pendulum period: " << period << " s\n";
  pendulumEnergy(period);
  constrainedPendulum(period);
  verletChain();
  pendulumChains();
  craneVibration();
  spinningTop();
}
