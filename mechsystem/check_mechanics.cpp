#include <algorithm>
#include <cmath>

#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
  MassSpringSystem<2> system;
  auto fix = system.addFix({{0, 0}});
  auto a = system.addMass({2, {1, 0.3}});
  auto b = system.addMass({3, {2, -0.2}});
  system.addSpring({0.7, 5, {fix, a}});
  system.addSpring({1.7, 7, {b, a}});
  system.addConstraint({1, {a, fix}});
  system.addConstraint({1, {a, b}});
  MSS_Function<2> rhs(system);
  Vector<> x = {1, 0.3, 2, -0.2, 0.4, -0.7};
  Vector<> left(6), right(6);
  Matrix<> jacobian(6, 6);
  rhs.evaluateDeriv(x, jacobian);

  double error = 0;
  constexpr double h = 1e-5;
  for (size_t j = 0; j < x.size(); ++j)
    {
      const double value = x(j);
      x(j) = value - h;
      rhs.evaluate(x, left);
      x(j) = value + h;
      rhs.evaluate(x, right);
      x(j) = value;
      for (size_t i = 0; i < x.size(); ++i)
        {
          const double difference = std::abs(jacobian(i, j) - (right(i) - left(i))/(2*h));
          if (!std::isfinite(difference))
            return 1;
          error = std::max(error, difference);
        }
    }
  std::cout << "Maximum Jacobian difference: " << error << '\n';
  if (!(error < 1e-8))
    return 1;

  MassSpringSystem<2> circle;
  fix = circle.addFix({{0, 0}});
  a = circle.addMass({2, {1, 0}, {0, 1}});
  circle.addConstraint({1, {fix, a}});
  auto force = std::make_shared<MSS_Function<2>>(circle);
  auto mass = std::make_shared<Projector>(3, 0, 2);
  Vector<> q(3), v(3), acc(3);
  circle.getState(q, v, acc);
  force->initializeAcceleration(q, v, acc);
  if (!(std::abs(q(2) + 2) < 1e-12 && std::abs(acc(0) + 1) < 1e-12))
    return 1;
  for (double rho : {1.0, 0.8})
    {
      circle.getState(q, v, acc);
      force->initializeAcceleration(q, v, acc);
      SolveODE_Alpha(1, 100, rho, q, v, acc, force, mass);
      if (!(std::abs(q(0) - std::cos(1.0)) < 1e-4 &&
            std::abs(q(1) - std::sin(1.0)) < 1e-4 &&
            std::abs(q(0)*q(0) + q(1)*q(1) - 1) < 1e-9 &&
            std::abs(q(2) + 2) < 1e-3))
        return 1;
    }

  MassSpringSystem<1> oscillator;
  fix = oscillator.addFix({{0}});
  a = oscillator.addMass({1, {1}});
  oscillator.addSpring({0, 4, {fix, a}});
  auto linear = std::make_shared<MSS_Function<1>>(oscillator);
  q = Vector<>{1};
  v = Vector<>{0};
  SolveODE_Newmark(10, 500, q, v, linear, std::make_shared<IdentityFunction>(1));
  if (!(std::abs(0.5*v(0)*v(0) + 2*q(0)*q(0) - 2) < 1e-9))
    return 1;
  q(0) = 1;
  v(0) = 0;
  SolveODE_Verlet(1, 100, q, v, linear);
  return std::abs(q(0) - std::cos(2.0)) < 1e-4 ? 0 : 1;
}
