#include <algorithm>
#include <cmath>
#include <iostream>

#include "fem/example_problem.hh"
#include "fem/mesh_reader.hh"
#include "fem/vtk_writer.hh"


int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " mesh.msh error.vtk\n";
    return 1;
  }

  const auto exact = fem::u_lshape;
  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  const fem::Problem problem{fem::f_lshape, fem::g_lshape,
                             [](double, double) { return 1.0; }};
  const auto solution = fem::solve(mesh, problem);
  hdnum::Vector<double> errors(mesh.points.size(), 0.0);
  double max_error = 0.0;
  for (std::size_t i = 0; i < mesh.points.size(); ++i) {
    const auto& point = mesh.points[i];
    errors[i] = std::abs(solution[i] - exact(point[0], point[1]));
    max_error = std::max(max_error, errors[i]);
  }
  fem::write_vtk(argv[2], mesh, errors, "absolute_error");
  std::cout << "Maximum error at the mesh points: " << max_error << "\n";
  std::cout << "Error written to " << argv[2] << "\n";
}

// cmake --build build --target test_results && ctest --test-dir build -R '^l_shape_results$' --output-on-failure
// ./build/tests/test_results meshes/l_shape.msh build/tests/l_shape_error.vtk