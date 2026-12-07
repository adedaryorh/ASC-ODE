#pragma once
#include "autodiff.hpp"
#include "models.hpp"

namespace ASC_ode {
template<class T> T legendre(int n,T x) {
  T previous(1), current=x;
  if(n==0) return previous;
  for(int k=2;k<=n;k++) {
    T next=(T(2*k-1)*x*current-T(k-1)*previous)/T(k);
    previous=current;
    current=next;
  }
  return current;
}
}
