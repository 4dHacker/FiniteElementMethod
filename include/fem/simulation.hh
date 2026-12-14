#pragma once

#include <functional>

#include "fem/mesh.hh"
#include "src/vector.hh"

namespace fem {

using ScalarFunction = std::function<double(double, double)>;

struct Problem {
  ScalarFunction f;
  ScalarFunction g;
  ScalarFunction K;
  ScalarFunction h = [](double, double) { return 0.0; };
};

hdnum::Vector<double> solve(const Mesh& mesh, const Problem& problem);

}