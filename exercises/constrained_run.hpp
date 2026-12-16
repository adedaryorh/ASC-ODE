#pragma once
#include "../mechsystem/mass_spring.hpp"
#include "../mechsystem/Newmark.hpp"
#include "models.hpp"
#include <fstream>
#include <iomanip>
using namespace ASC_ode;

// Initialize multipliers from c'' = grad(c) a + 2 |relative velocity|^2 = 0.
template<int D>
void constrainedRun(MassSpringSystem<D>& system,const std::string& name,
                    double rho,double end,int steps) {
  auto f=std::make_shared<MSS_Function<D>>(system);
  const size_t n=D*system.masses().size(), count=system.constraints().size(), dim=f->dimX();
  Vector<> x(dim),v(dim),a(dim),force(dim); x=0.;v=0.;a=0.;
  system.getState(x,v,a);
  Matrix<> j(dim,dim); f->evaluateDeriv(x,j); f->evaluate(x,force);
  if(count) {
    Matrix<> normal(count,count); Vector<> residual(count);
    for(size_t i=0;i<count;i++) {
      auto ends=system.constraints()[i].connectors;
      Vec<D> relative=0.;
      for(int e=0;e<2;e++) if(ends[e].type==Connector::MASS)
        for(int k=0;k<D;k++) relative(k)+=(e?1.:-1.)*system.masses()[ends[e].nr].vel(k);
      residual(i)=-2*std::pow(norm(relative),2);
      for(size_t k=0;k<n;k++) residual(i)-=j(n+i,k)*force(k);
      for(size_t b=0;b<count;b++) {
        normal(i,b)=0;
        for(size_t k=0;k<n;k++) normal(i,b)+=j(n+i,k)*j(k,n+b);
      }
    }
    calcInverse(normal); x.range(n,dim)=normal*residual;
  }
  f->evaluate(x,force); a.range(0,n)=force.range(0,n);
  // Compare the complete analytical Jacobian (including the multiplier rows)
  // with a central difference at a displaced state.
  Vector<> probe=x,plus(dim),minus(dim);
  for(size_t i=0;i<n;i++) probe(i)+=.01*std::sin(i+1);
  f->evaluateDeriv(probe,j); double worst=0;
  for(size_t col=0;col<dim;col++) {
    const double old=probe(col),eps=1e-6;
    probe(col)=old+eps; f->evaluate(probe,plus);
    probe(col)=old-eps; f->evaluate(probe,minus); probe(col)=old;
    for(size_t row=0;row<dim;row++)
      worst=std::max(worst,std::abs(j(row,col)-(plus(row)-minus(row))/(2*eps)));
  }
  if(worst>1e-5) throw std::runtime_error("Mechanical Jacobian mismatch");
  auto mass=std::make_shared<Projector>(dim,0,n);
  std::ofstream out(name+".csv");out<<"t";
  for(size_t i=0;i<n;i++) out<<",x"<<i;
  for(size_t i=0;i<count;i++) out<<",c"<<i<<",lambda"<<i;
  out<<'\n'<<std::setprecision(15);
  double maxDrift=0;
  auto record=[&](double t,VectorView<> state) {
    out<<t; f->evaluate(state,force);
    for(size_t i=0;i<n;i++) out<<','<<state(i);
    for(size_t i=n;i<dim;i++) {
      out<<','<<force(i)<<','<<state(i);
      maxDrift=std::max(maxDrift,std::abs(force(i)));
    }
    out<<'\n';
  };
  record(0,x); SolveODE_Alpha(end,steps,rho,x,v,a,f,mass,record);
  std::cout<<name<<" max constraint "<<maxDrift<<" Jacobian mismatch "<<worst<<'\n';
}
