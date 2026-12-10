#pragma once
#include "models.hpp"
#include <fstream>
#include <iomanip>

namespace ASC_ode {
inline void springTrace(TimeStepper& method, const std::string& filename,
                        int stepsPerPeriod, int periods = 1) {
  Vector<> state = {1, 0};
  const double h = 2 * std::numbers::pi / stepsPerPeriod;
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Cannot write " + filename);
  out << "t,p,v\n0,1,0\n" << std::setprecision(16);
  for (int step = 1; step <= periods * stepsPerPeriod; ++step) {
    method.doStep(h, state);
    out << step * h << ',' << state(0) << ',' << state(1) << '\n';
  }
}
}
