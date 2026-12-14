#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "fem/example_problem.hh"
#include "fem/mesh_reader.hh"
#include "fem/vtk_writer.hh"

namespace {
std::string result_timestamp() {
  const std::time_t now = std::chrono::system_clock::to_time_t(
      std::chrono::system_clock::now());
  const std::tm* local_time = std::localtime(&now);
  if (local_time == nullptr) {
    throw std::runtime_error("Cannot determine local time for result filenames");
  }

  std::ostringstream timestamp;
  timestamp << std::put_time(local_time, "%H-%M_%d-%m");
  return timestamp.str();
}

std::string add_timestamp(const std::string& path,
                          const std::string& timestamp) {
  const std::filesystem::path output_path(path);
  return (output_path.parent_path() /
          (output_path.stem().string() + "_" +
           output_path.extension().string()))
      .string();
  /* return (output_path.parent_path() /
          (output_path.stem().string() + "_" + timestamp +
           output_path.extension().string()))
      .string();*/
}

template <typename ExactSolution>
void run_example(const std::string& name, const fem::Problem& problem,
                 ExactSolution exact, const std::string& mesh_name = "") {
  const std::string mesh_path =
      "meshes/" + (mesh_name.empty() ? name : mesh_name) + ".msh";
  const std::string timestamp = result_timestamp();
  const std::string solution_path =
      add_timestamp("results/" + name + "_solution.vtk", timestamp);
  const std::string exact_path =
      add_timestamp("results/exact_values/" + name + "_exact.vtk", timestamp);
  const std::string error_path =
      add_timestamp("results/error_values/" + name + "_absolute_error.vtk",
                    timestamp);

  const fem::Mesh mesh = fem::read_gmsh_msh(mesh_path);
  const auto solution = fem::solve(mesh, problem);
  hdnum::Vector<double> exact_values(mesh.points.size(), 0.0);
  hdnum::Vector<double> errors(mesh.points.size(), 0.0);
  double max_error = 0.0;
  for (std::size_t i = 0; i < mesh.points.size(); ++i) {
    const auto& point = mesh.points[i];
    exact_values[i] = exact(point[0], point[1]);
    errors[i] = std::abs(solution[i] - exact_values[i]);
    max_error = std::max(max_error, errors[i]);
  }

  fem::write_vtk(solution_path, mesh, solution);
  fem::write_vtk(exact_path, mesh, exact_values, "exact_solution");
  fem::write_vtk(error_path, mesh, errors, "absolute_error");
  std::cout << name << ": maximum nodal error = " << max_error << '\n'
            << "  solution: " << solution_path << '\n'
            << "  exact: " << exact_path << '\n'
            << "  error: " << error_path << '\n';
}

bool run_named_example(const std::string& name) {
  const auto unit_diffusion = [](double, double) { return 1.0; };

  if (name == "square") {
    run_example(name, {fem::f_square, fem::g_square, unit_diffusion},
                fem::u_square);
  } else if (name == "square_mixed") {
    run_example(name,
                {fem::f_square_mixed, fem::g_square_mixed, unit_diffusion,
                 fem::h_square_mixed},
                fem::u_square_mixed);
  } else if (name == "square_mixed_zero_flux") {
    run_example(name,
                {fem::f_square_mixed_zero_flux,
                 fem::g_square_mixed_zero_flux, unit_diffusion,
                 fem::h_square_mixed_zero_flux},
                fem::u_square_mixed_zero_flux, "square_mixed");
  } else if (name == "disk") {
    run_example(name, {fem::f_disk, fem::g_disk, unit_diffusion}, fem::u_disk);
  } else if (name == "l_shape" || name == "l_shape_highres") {
    run_example(name, {fem::f_lshape, fem::g_lshape, unit_diffusion},
                fem::u_lshape);
  } else {
    return false;
  }
  return true;
}

void prepare_result_directories() {
  std::filesystem::create_directories("results/error_values");
  std::filesystem::create_directories("results/exact_values");
}

void run_all_examples() {
  prepare_result_directories();
  for (const std::string name : {"square", "square_mixed",
                                 "square_mixed_zero_flux", "disk", "l_shape",
                                 "l_shape_highres"}) {
    run_named_example(name);
  }
}

}

int main(int argc, char** argv) {
  if (argc == 3 && std::string(argv[1]) == "--example") {
    prepare_result_directories();
    if (!run_named_example(argv[2])) {
      std::cerr << "Unknown example '" << argv[2]
                << "'. Choose square, square_mixed, "
                   "square_mixed_zero_flux, disk, l_shape, or l_shape_highres.\n";
      return 1;
    }
    return 0;
  }

  if (argc == 2 && std::string(argv[1]) == "--all") {
    run_all_examples();
    return 0;
  }

  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " mesh.msh [output.vtk]\n"
              << "       " << argv[0] << " --example NAME\n"
              << "       " << argv[0] << " --all\n";
    return 1;
  }

  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  for (std::size_t i = 0; i < mesh.on_boundary.size(); ++i) {
    std::cout << "Point " << i << " boundary: " << mesh.on_boundary[i] << " dirichlet: " << mesh.on_boundary_dirichlet[i] << " neumann: " << mesh.on_boundary_neumann[i] << "\n";
  }
  const auto solution = fem::solve(mesh, fem::example_problem);
  const std::string timestamp = result_timestamp();
  const std::string output = add_timestamp(
      argc > 2 ? argv[2] : "results/solution.vtk", timestamp);
  fem::write_vtk(output, mesh, solution);
  std::cout << "Solution written to " << output << "\n";
}