#pragma once
#include <array>
#include <cstddef>
#include <vector>

// Boundary vertices shared by different edge types occur in both vertex lists.

namespace fem {

// Note: Indices are 0-based.
struct Mesh {
  std::vector<std::array<double, 2>> points;
  std::vector<std::array<std::size_t, 3>> triangles;
  std::vector<bool> on_boundary;
  std::vector<bool> on_boundary_neumann;
  std::vector<bool> on_boundary_dirichlet;
  std::vector<std::array<std::size_t, 2>> neumann_edges;
  std::vector<std::array<std::size_t, 2>> dirichlet_edges;
};

}
