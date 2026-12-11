#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <array>
#include <cmath>
#include <vector>

#include <Newton.hpp>

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};

struct DistanceConstraint
{
  double length;
  std::array<Connector,2> connectors;
};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s); 
    return m_springs.size()-1;
  }

  size_t addConstraint (DistanceConstraint constraint)
  {
    const auto [a, b] = constraint.connectors;
    if (!std::isfinite(constraint.length) || constraint.length <= 0 ||
        (a.type == Connector::FIX && b.type == Connector::FIX) ||
        (a.type == b.type && a.nr == b.nr))
      throw std::invalid_argument("A distance constraint requires a positive length and distinct endpoints with a moving mass");
    for (const auto c : constraint.connectors)
      if (c.type == Connector::FIX ? c.nr >= m_fixes.size() : c.nr >= m_masses.size())
        throw std::out_of_range("Distance constraint endpoint does not exist");
    m_constraints.push_back(constraint);
    return m_constraints.size()-1;
  }

  size_t positionSize() const { return D*m_masses.size(); }
  size_t stateSize() const { return positionSize() + m_constraints.size(); }
  const auto & constraints() const { return m_constraints; }

  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    values.range(positionSize(), stateSize()) = 0.0;
    dvalues.range(positionSize(), stateSize()) = 0.0;
    ddvalues.range(positionSize(), stateSize()) = 0.0;
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// Physical rows contain M^{-1} F. The remaining rows contain c(q).
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
  static constexpr std::array<double,2> signs{1, -1};

  Vec<D> position(Connector connector, MatrixView<double> q) const
  {
    if (connector.type == Connector::FIX)
      return mss.fixes()[connector.nr].pos;
    return Vec<D>(q.row(connector.nr));
  }

  Vec<D> displacement(const std::array<Connector,2> & connectors,
                      MatrixView<double> q) const
  {
    return Vec<D>(position(connectors[0], q) - position(connectors[1], q));
  }

public:
  MSS_Function(MassSpringSystem<D> & system) : mss(system) { }

  size_t dimX() const override { return mss.stateSize(); }
  size_t dimF() const override { return dimX(); }

  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    const size_t n = mss.positionSize();
    auto q = x.asMatrix(mss.masses().size(), D);
    auto force = f.asMatrix(mss.masses().size(), D);
    for (size_t i = 0; i < mss.masses().size(); ++i)
      force.row(i) = mss.getGravity();

    for (const auto & spring : mss.springs())
      {
        const auto d = displacement(spring.connectors, q);
        double stretch = 1.0;
        if (spring.length != 0)
          {
            const double r = norm(d);
            if (r == 0)
              throw std::domain_error("Coincident endpoints of a spring with nonzero rest length");
            stretch -= spring.length/r;
          }
        for (size_t i = 0; i < 2; ++i)
          {
            const auto c = spring.connectors[i];
            if (c.type == Connector::MASS)
              force.row(c.nr) -= signs[i]*spring.stiffness*stretch/mss.masses()[c.nr].mass * d;
          }
      }

    for (size_t k = 0; k < mss.constraints().size(); ++k)
      {
        const auto & constraint = mss.constraints()[k];
        const auto d = displacement(constraint.connectors, q);
        f(n+k) = 0.5*(dot(d, d) - constraint.length*constraint.length);
        for (size_t i = 0; i < 2; ++i)
          {
            const auto c = constraint.connectors[i];
            if (c.type == Connector::MASS)
              force.row(c.nr) += signs[i]*x(n+k)/mss.masses()[c.nr].mass * d;
          }
      }
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    const size_t n = mss.positionSize();
    auto q = x.asMatrix(mss.masses().size(), D);
    df = 0.0;

    for (const auto & spring : mss.springs())
      {
        const auto d = displacement(spring.connectors, q);
        double stretch = 1.0, radial = 0.0;
        if (spring.length != 0)
          {
            const double r = norm(d);
            if (r == 0)
              throw std::domain_error("Coincident endpoints of a spring with nonzero rest length");
            stretch -= spring.length/r;
            radial = spring.length/(r*r*r);
          }
        for (size_t i = 0; i < 2; ++i)
          for (size_t j = 0; j < 2; ++j)
            {
              const auto a = spring.connectors[i], b = spring.connectors[j];
              if (a.type != Connector::MASS || b.type != Connector::MASS)
                continue;
              const double scale = -signs[i]*signs[j]*spring.stiffness/mss.masses()[a.nr].mass;
              for (size_t u = 0; u < D; ++u)
                for (size_t v = 0; v < D; ++v)
                  df(D*a.nr+u, D*b.nr+v) += scale*((u == v ? stretch : 0.0) + radial*d(u)*d(v));
            }
      }

    for (size_t k = 0; k < mss.constraints().size(); ++k)
      {
        const auto & constraint = mss.constraints()[k];
        const auto d = displacement(constraint.connectors, q);
        for (size_t i = 0; i < 2; ++i)
          {
            const auto a = constraint.connectors[i];
            if (a.type != Connector::MASS)
              continue;
            const double invMass = 1.0/mss.masses()[a.nr].mass;
            for (size_t u = 0; u < D; ++u)
              {
                df(n+k, D*a.nr+u) += signs[i]*d(u);
                df(D*a.nr+u, n+k) += signs[i]*d(u)*invMass;
              }
            for (size_t j = 0; j < 2; ++j)
              {
                const auto b = constraint.connectors[j];
                if (b.type == Connector::MASS)
                  for (size_t u = 0; u < D; ++u)
                    df(D*a.nr+u, D*b.nr+u) += signs[i]*signs[j]*x(n+k)*invMass;
              }
          }
      }
  }

  // With consistent positions and velocities, solve c'' = G a + |v_rel|^2 = 0.
  void initializeAcceleration(VectorView<double> x, VectorView<double> v,
                              VectorView<double> a) const
  {
    const size_t n = mss.positionSize(), dim = dimX();
    auto lambda = x.range(n, dim);
    lambda = 0.0;
    evaluate(x, a);
    if (n == dim)
      return;

    Matrix<> jac(dim, dim);
    evaluateDeriv(x, jac);
    auto gradient = jac.rowRange(n, dim).colRange(0, n);
    auto force = jac.rowRange(0, n).colRange(n, dim);
    Matrix<> gram(dim-n, dim-n);
    gram = gradient*force;
    Vector<> rhs(dim-n);
    rhs = -1.0*(gradient*a.range(0, n));
    auto velocity = v.asMatrix(mss.masses().size(), D);
    for (size_t k = 0; k < mss.constraints().size(); ++k)
      {
        Vec<D> relative = 0.0;
        const auto & connectors = mss.constraints()[k].connectors;
        for (size_t i = 0; i < 2; ++i)
          if (connectors[i].type == Connector::MASS)
            relative = relative + signs[i]*velocity.row(connectors[i].nr);
        rhs(k) -= dot(relative, relative);
      }
    calcInverse(gram);
    lambda = gram*rhs;
    for (size_t k = 0; k < lambda.size(); ++k)
      if (!std::isfinite(lambda(k)))
        throw std::domain_error("Distance constraints must be independent");
    evaluate(x, a);
    a.range(n, dim) = 0.0;
  }
};

#endif
