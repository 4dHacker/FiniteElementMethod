#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "fem/mesh_reader.hh"

int main(int argc, char** argv) {
  if (argc != 8) {
    std::cerr << "Expected paths to legacy, mixed and invalid meshes\n";
    return 1;
  }

  const auto msh2 = fem::read_gmsh_msh(argv[1]);
  if (msh2.points.size() != 142 || msh2.triangles.empty() ||
      std::none_of(msh2.on_boundary.begin(), msh2.on_boundary.end(),
                   [](bool boundary) { return boundary; }) ||
      msh2.on_boundary != msh2.on_boundary_dirichlet ||
      !msh2.neumann_edges.empty()) {
    std::cerr << "MSH2 mesh was not read correctly\n";
    return 1;
  }

  const auto msh4 = fem::read_gmsh_msh(argv[2]);
  if (msh4.points.size() != 3 || msh4.triangles.size() != 1 ||
      std::count(msh4.on_boundary.begin(), msh4.on_boundary.end(), true) != 3 ||
      msh4.on_boundary != msh4.on_boundary_dirichlet ||
      !msh4.neumann_edges.empty() ||
      msh4.triangles[0] != std::array<std::size_t, 3>{0, 1, 2}) {
    std::cerr << "MSH4 mesh was not read correctly\n";
    return 1;
  }

  const auto mixed = fem::read_gmsh_msh(argv[3]);
  if (mixed.dirichlet_edges.size() != 4 || mixed.neumann_edges.size() != 12) {
    std::cerr << "Mixed MSH2 edge classification is wrong\n";
    return 1;
  }
  for (std::size_t i = 0; i < mixed.points.size(); ++i) {
    const auto& p = mixed.points[i];
    const auto near = [](double a, double b) { return std::abs(a - b) < 1e-10; };
    const bool dirichlet = near(p[0], 0);
    const bool neumann = near(p[0], 1) || near(p[1], 0) || near(p[1], 1);
    if (mixed.on_boundary_dirichlet[i] != dirichlet ||
        mixed.on_boundary_neumann[i] != neumann ||
        mixed.on_boundary[i] != (dirichlet || neumann)) {
      std::cerr << "Mixed MSH2 vertex classification is wrong\n";
      return 1;
    }
  }

  const auto mixed4 = fem::read_gmsh_msh(argv[4]);
  if (mixed4.dirichlet_edges != std::vector<std::array<std::size_t, 2>>{{2, 0}} ||
      mixed4.neumann_edges != std::vector<std::array<std::size_t, 2>>{{0, 1}, {1, 2}} ||
      mixed4.on_boundary_dirichlet != std::vector<bool>{true, false, true} ||
      mixed4.on_boundary_neumann != std::vector<bool>{true, true, true}) {
    std::cerr << "Mixed MSH4 classification is wrong\n";
    return 1;
  }

  try {
    fem::read_gmsh_msh(argv[5]);
    std::cerr << "Unclassified mixed boundary was accepted\n";
    return 1;
  } catch (const std::runtime_error&) {
  }

  const auto disk = fem::read_gmsh_msh(argv[6]);
  if (disk.dirichlet_edges.empty() || !disk.neumann_edges.empty() ||
      disk.on_boundary != disk.on_boundary_dirichlet) {
    std::cerr << "Legacy MSH4 physical boundaries were not read correctly\n";
    return 1;
  }

  try {
    fem::read_gmsh_msh(argv[7]);
    std::cerr << "Conflicting mixed boundary was accepted\n";
    return 1;
  } catch (const std::runtime_error&) {
  }

  return 0;
}
