#include <algorithm>
#include <cmath>
#include <iostream>

#include "fem/example_problem.hh"
#include "fem/mesh_reader.hh"

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "Expected path to the mixed-boundary mesh\n";
    return 1;
  }

  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  const auto unit_diffusion = [](double, double) { return 1.0; };

  const fem::Problem zero_flux_problem{
      fem::f_square_mixed_zero_flux, fem::g_square_mixed_zero_flux,
      unit_diffusion, fem::h_square_mixed_zero_flux};
  const auto zero_flux_solution = fem::solve(mesh, zero_flux_problem);
  double zero_flux_error = 0.0;
  for (std::size_t i = 0; i < mesh.points.size(); ++i) {
    const auto& point = mesh.points[i];
    zero_flux_error =
        std::max(zero_flux_error,
                 std::abs(zero_flux_solution[i] -
                          fem::u_square_mixed_zero_flux(point[0], point[1])));
  }
  if (zero_flux_error > 0.01) {
    std::cerr << "Homogeneous mixed-boundary solution error is too large: "
              << zero_flux_error << '\n';
    return 1;
  }

  const fem::Problem nonzero_flux_problem{
      fem::f_square_mixed, fem::g_square_mixed, unit_diffusion,
      fem::h_square_mixed};
  const auto nonzero_flux_solution = fem::solve(mesh, nonzero_flux_problem);
  double nonzero_flux_error = 0.0;
  for (std::size_t i = 0; i < mesh.points.size(); ++i) {
    const auto& point = mesh.points[i];
    nonzero_flux_error =
        std::max(nonzero_flux_error,
                 std::abs(nonzero_flux_solution[i] -
                          fem::u_square_mixed(point[0], point[1])));
  }
  if (nonzero_flux_error > 1e-10) {
    std::cerr << "Nonzero mixed-boundary solution error is too large: "
              << nonzero_flux_error << '\n';
    return 1;
  }

  return 0;
}
