#include <iostream>
#include <string>

#include "fem/example_problem.hh"
#include "fem/mesh_reader.hh"
#include "fem/vtk_writer.hh"

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " mesh.msh [output.vtk]\n";
    return 1;
  }

  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  const auto solution = fem::solve(mesh, fem::example_problem);
  const std::string output = argc > 2 ? argv[2] : "results/solution.vtk";
  fem::write_vtk(output, mesh, solution);
  std::cout << "Solution written to " << output << "\n";
}
