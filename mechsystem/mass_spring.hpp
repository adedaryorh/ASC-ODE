#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

#include <vector.hpp>
#include <matrix.hpp>
#include <inverse.hpp>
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

// scalar product of two small vectors
template <size_t S>
inline double dotD (const Vec<S> & a, const Vec<S> & b) { double s = 0; for (size_t i = 0; i < S; i++) s += a(i)*b(i); return s; }

// Fixes the distance of two points (masses or fixed points) to `length`:  c(x) = |p1-p2|^2 - length^2 = 0.
// It is enforced by a Lagrange parameter (one per constraint, an additional unknown after the positions).
class DistanceConstraint
{
public:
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
  std::vector<double> m_lambda;       // Lagrange parameter of every distance constraint
  Vec<D> m_gravity=0.0;
  double m_newtonG = 0.0;   // gravitational constant G of the attraction between masses; 0 = no attraction
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  void setNewtonG (double G) { m_newtonG = G; }
  double getNewtonG() const { return m_newtonG; }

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

  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }

  size_t addConstraint (DistanceConstraint c)
  {
    m_constraints.push_back (c);
    m_lambda.push_back (0.0);
    return m_constraints.size()-1;
  }
  auto & constraints() { return m_constraints; }
  auto & lambdas() { return m_lambda; }

  // dimension of the state: D positions per mass, then one Lagrange parameter per constraint
  size_t stateDim() const { return D*m_masses.size() + m_constraints.size(); }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    size_t nd = D*m_masses.size();
    auto valmat = values.range(0, nd).asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.range(0, nd).asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.range(0, nd).asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
    for (size_t c = 0; c < m_constraints.size(); c++)   // the Lagrange parameters: no velocity and acceleration
      {
        values(nd+c) = m_lambda[c];
        dvalues(nd+c) = 0.0;
        ddvalues(nd+c) = 0.0;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    size_t nd = D*m_masses.size();
    auto valmat = values.range(0, nd).asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.range(0, nd).asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.range(0, nd).asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
    for (size_t c = 0; c < m_constraints.size(); c++)
      m_lambda[c] = values(nd+c);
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


// right-hand side for the Newmark solvers: the accelerations M^{-1} F(x) of all masses
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  // positions of the masses, then (with distance constraints) one Lagrange parameter per constraint
  virtual size_t dimX() const override { return mss.stateDim(); }
  virtual size_t dimF() const override { return mss.stateDim(); }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f = 0.0;

    size_t nd = D*mss.masses().size();
    auto xmat = x.range(0, nd).asMatrix(mss.masses().size(), D);
    auto fmat = f.range(0, nd).asMatrix(mss.masses().size(), D);

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    // Newton gravity between every pair of masses (i<j):
    //   force on i = + G m_i m_j (x_j - x_i) / |x_j - x_i|^3,  force on j = the same with opposite sign
    if (mss.getNewtonG() != 0.0)
      for (size_t i = 0; i < mss.masses().size(); i++)
        for (size_t j = i+1; j < mss.masses().size(); j++)
          {
            Vec<D> xi = xmat.row(i);
            Vec<D> xj = xmat.row(j);
            double dist = norm(xj-xi);
            double factor = mss.getNewtonG() * mss.masses()[i].mass * mss.masses()[j].mass / (dist*dist*dist);
            Vec<D> force = factor * (xj-xi);
            fmat.row(i) += force;
            fmat.row(j) -= force;
          }

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX)
          p1 = mss.fixes()[c1.nr].pos;
        else
          p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX)
          p2 = mss.fixes()[c2.nr].pos;
        else
          p2 = xmat.row(c2.nr);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }

    // Distance constraints  c = |p1-p2|^2 - l^2 = 0.  The force is lambda * grad c:  +2 lambda (p1-p2) on p1,  -2 lambda (p1-p2) on p2
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        auto [c1,c2] = mss.constraints()[k].connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX) p1 = mss.fixes()[c1.nr].pos; else p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX) p2 = mss.fixes()[c2.nr].pos; else p2 = xmat.row(c2.nr);
        double lambda = x(nd+k);
        Vec<D> dp = p1-p2;
        Vec<D> force = (2*lambda) * dp;
        if (c1.type == Connector::MASS) fmat.row(c1.nr) += force;
        if (c2.type == Connector::MASS) fmat.row(c2.nr) -= force;
        f(nd+k) = dotD(dp, dp) - mss.constraints()[k].length * mss.constraints()[k].length;   // rows of the constraints: c(x)
      }

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;
  }
  
  // Exact derivative of the spring forces (exercise of the lecture). Gravity is constant and has no derivative.
  // For one spring with ends p1, p2:  r = |p2-p1|, u = (p2-p1)/r, force on mass 1:  F1 = k (r-l) u,  F2 = -F1.
  //   J := dF1/dp2 = k u u^T + k (r-l)/r (I - u u^T),   dF1/dp1 = -J,   dF2/dp2 = -J,   dF2/dp1 = +J.
  // Every block is divided by the mass of its row. With Newton gravity switched on we use the numerical derivative.
  virtual void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    if (!useExactDerivative || mss.getNewtonG() != 0.0)
      {
        evaluateDerivNumerical (x, df);
        return;
      }

    df = 0.0;
    size_t nd = D*mss.masses().size();
    auto xmat = x.range(0, nd).asMatrix(mss.masses().size(), D);

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX) p1 = mss.fixes()[c1.nr].pos; else p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX) p2 = mss.fixes()[c2.nr].pos; else p2 = xmat.row(c2.nr);

        double r = norm(p2-p1);
        Vec<D> u = (1.0/r) * (p2-p1);
        double k = spring.stiffness;
        double kr = k * (r-spring.length) / r;

        for (size_t a = 0; a < D; a++)
          for (size_t b = 0; b < D; b++)
            {
              double J = k*u(a)*u(b) + kr*((a==b ? 1.0 : 0.0) - u(a)*u(b));
              if (c1.type == Connector::MASS)
                {
                  double inv = 1.0/mss.masses()[c1.nr].mass;
                  if (c2.type == Connector::MASS) df(D*c1.nr+a, D*c2.nr+b) += inv*J;
                  df(D*c1.nr+a, D*c1.nr+b) -= inv*J;
                }
              if (c2.type == Connector::MASS)
                {
                  double inv = 1.0/mss.masses()[c2.nr].mass;
                  df(D*c2.nr+a, D*c2.nr+b) -= inv*J;
                  if (c1.type == Connector::MASS) df(D*c2.nr+a, D*c1.nr+b) += inv*J;
                }
            }
      }

    // Distance constraints: the blocks of  lambda * grad c / mass  and of the constraint row c(x)
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        auto [c1,c2] = mss.constraints()[k].connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX) p1 = mss.fixes()[c1.nr].pos; else p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX) p2 = mss.fixes()[c2.nr].pos; else p2 = xmat.row(c2.nr);
        Vec<D> delta = p1-p2;
        double lambda = x(nd+k);
        for (size_t a = 0; a < D; a++)
          {
            if (c1.type == Connector::MASS)
              {
                double inv = 1.0/mss.masses()[c1.nr].mass;
                df(D*c1.nr+a, D*c1.nr+a) += 2*lambda*inv;
                if (c2.type == Connector::MASS) df(D*c1.nr+a, D*c2.nr+a) -= 2*lambda*inv;
                df(D*c1.nr+a, nd+k) += 2*delta(a)*inv;
                df(nd+k, D*c1.nr+a) += 2*delta(a);
              }
            if (c2.type == Connector::MASS)
              {
                double inv = 1.0/mss.masses()[c2.nr].mass;
                df(D*c2.nr+a, D*c2.nr+a) += 2*lambda*inv;
                if (c1.type == Connector::MASS) df(D*c2.nr+a, D*c1.nr+a) -= 2*lambda*inv;
                df(D*c2.nr+a, nd+k) -= 2*delta(a)*inv;
                df(nd+k, D*c2.nr+a) -= 2*delta(a);
              }
          }
      }
  }

  bool useExactDerivative = true;       // false: numerical derivative (for comparison)

  void evaluateDerivNumerical (VectorView<double> x, MatrixView<double> df) const
  {
    double eps = 1e-8;
    Vector<> xl(dimX()), xr(dimX()), fl(dimF()), fr(dimF());
    for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xl(i) -= eps;
        xr = x;
        xr(i) += eps;
        evaluate (xl, fl);
        evaluate (xr, fr);
        df.col(i) = 1/(2*eps) * (fr-fl);
      }
  }
  
};


// Consistent start for a system with distance constraints (the Lagrange parameters and the accelerations are unknown
// at the start): from the positions and velocities of the masses we compute
//   a = a_free + M^{-1} C^T lambda   with the constraint  c'' = 0  (c twice differentiated):
//   C M^{-1} C^T lambda = - C a_free - C' v,   C = grad c,   C a_free = 2 (p1-p2).(a1-a2),   C' v = 2 |v1-v2|^2
// and store lambda and the accelerations in the system. The velocities must fit the constraints, (p1-p2).(v1-v2) = 0.
template <int D>
void makeConsistent (MassSpringSystem<D> & mss)
{
  size_t nm = mss.masses().size(), nc = mss.constraints().size(), nd = D*nm;
  Vector<> x(mss.stateDim()), dx(mss.stateDim()), ddx(mss.stateDim()), f(mss.stateDim());
  mss.getState (x, dx, ddx);
  for (size_t k = 0; k < nc; k++) x(nd+k) = 0.0;           // without constraint forces: a_free
  MSS_Function<D> func(mss);
  func.evaluate (x, f);

  auto position = [&](Connector c) { Vec<D> p; if (c.type == Connector::FIX) p = mss.fixes()[c.nr].pos; else for (size_t a = 0; a < D; a++) p(a) = x(D*c.nr+a); return p; };
  auto velocity = [&](Connector c) { Vec<D> v = 0.0; if (c.type == Connector::MASS) for (size_t a = 0; a < D; a++) v(a) = dx(D*c.nr+a); return v; };
  auto afree = [&](Connector c) { Vec<D> v = 0.0; if (c.type == Connector::MASS) for (size_t a = 0; a < D; a++) v(a) = f(D*c.nr+a); return v; };
  auto invmass = [&](Connector c) { return c.type == Connector::MASS ? 1.0/mss.masses()[c.nr].mass : 0.0; };

  // gradient C of every constraint with respect to the mass positions (row k of a dense matrix) and the right-hand side
  Matrix<> C(nc, nd), S(nc, nc);
  Vector<> rhs(nc);
  C = 0.0;
  for (size_t k = 0; k < nc; k++)
    {
      auto [c1,c2] = mss.constraints()[k].connectors;
      Vec<D> delta = position(c1) - position(c2);
      Vec<D> dv = velocity(c1) - velocity(c2);
      Vec<D> da = afree(c1) - afree(c2);
      for (size_t a = 0; a < D; a++)
        {
          if (c1.type == Connector::MASS) C(k, D*c1.nr+a) += 2*delta(a);
          if (c2.type == Connector::MASS) C(k, D*c2.nr+a) -= 2*delta(a);
        }
      rhs(k) = -2*dotD(delta, da) - 2*dotD(dv, dv);
    }
  for (size_t k = 0; k < nc; k++)
    for (size_t l = 0; l < nc; l++)
      {
        double s = 0;
        for (size_t i = 0; i < nm; i++)
          for (size_t a = 0; a < D; a++)
            s += C(k, D*i+a) * C(l, D*i+a) / mss.masses()[i].mass;
        S(k,l) = s;
      }
  calcInverse (S);
  Vector<> lambda(nc);
  for (size_t k = 0; k < nc; k++)
    {
      lambda(k) = 0;
      for (size_t l = 0; l < nc; l++) lambda(k) += S(k,l) * rhs(l);
    }
  for (size_t i = 0; i < nm; i++)
    for (size_t a = 0; a < D; a++)
      {
        double s = f(D*i+a);
        for (size_t k = 0; k < nc; k++) s += C(k, D*i+a) * lambda(k) / mss.masses()[i].mass;
        ddx(D*i+a) = s;
      }
  for (size_t k = 0; k < nc; k++) { x(nd+k) = lambda(k); ddx(nd+k) = 0.0; }
  mss.setState (x, dx, ddx);
}

#endif
