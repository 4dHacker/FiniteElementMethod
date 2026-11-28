#include <cmath>
#include <iostream>

#include "fem/mesh_reader.hh" // reads a .msh file and fills a Mesh object (defined in mesh.hh) for us to use here
#include "fem/vtk_writer.hh" // writes the solution into a .vtk file for the visualization in ParaView
#include "hdnum.hh"  // collects all modules of the hdnum library. We use Vector, SparseMatrix and the sparse LU solver



int main(int argc, char** argv) {

// Part 1: Access the input and prepare the objects


  // Test whether the program has received a mesh file; if not, print how to use it and terminate
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " mesh.msh\n";
    return 1;
  }

  // Use a function from mesh_reader.hh to read the mesh, then give its points and triangles short names (references, nothing is copied)
  
  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  const auto& points = mesh.points;
  const auto& triangles = mesh.triangles;
  

// Part 2: Create a few examples of f to test the program: Uncomment the version of f that you want to use and comment out the others.

  // First example for f, use with square.msh: f is a product of two sine functions -> the result should look like a hill with a square base
  /*
  const double pi = std::acos(-1.0);  // We get pi as the arccos of -1
  auto f = [pi](double x, double y) {   // Define f as a function which accepts x and y
    return 2.0 * pi * pi * std::sin(pi * x) * std::sin(pi * y);
  };
  */
  
  // Second example for f, use with disk.msh: here f(x, y) = 4 is a constant function -> the result should look like a rotationally symmetric dome
  /*
  auto f = [](double, double) { return 4.0; };
  */

  // Third example for f, use with l_shape.msh: f is the negative Laplacian of a polynomial. The domain is L-shaped in the xy-plane, the result shows two hills and a valley
  
  // a) We define p(t) = t * (1-t) * (t-1/2)
  const auto p = [](double t) { return t * (1.0 - t) * (t - 0.5); };
  
  // b) We define p''(t) = 3 - 6t 
  const auto p_second = [](double t) { return 3.0 - 6.0 * t; };
  
  // c) Let u(x, y) = p(x) * p(y)

  // d) Then, we define f = - Δu(x, y) = - (p''(x) * p(y) + p(x) * p''(y))
  auto f = [p, p_second](double x, double y) {
    return -(p_second(x) * p(y) + p(x) * p_second(y));
  };


// Part 3

  std::cout << points.size() << " points, " << triangles.size() << " triangles\n";

  //initialising sparse matrix builder and vectors
  const std::size_t N = points.size();
  hdnum::SparseMatrix<double>::builder builder(N, N);
  hdnum::Vector<double> B(N, 0.0);
  hdnum::Vector<double> z(N, 0.0);

  //generating Matrix
  for (const auto& T : triangles) {
    //getting triangle vertices
    auto [i0, i1, i2] = T;
    const auto& [x0, y0] = points[i0];
    const auto& [x1, y1] = points[i1];
    const auto& [x2, y2] = points[i2];
    
    //area of the triangle
    double area = 0.5 * std::abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0));
    
    //Gradients of Hutfunction
    double beta[3] = {y1-y2, y2-y0, y0-y1};
    double gamma[3] = {x2-x1, x0-x2, x1-x0};
    
    //local stiffness matrix for the triangle
    double A_loc[3][3];
    double c = f((x0 + x1 + x2) / 3.0, (y0 + y1 + y2) / 3.0)*area/3;

    for (int i = 0; i < 3; i++) {
      auto a = T[i];
      B[a] += c;
      for (int j = 0; j < 3; j++) {
        auto b = T[j];
        A_loc[i][j] = (beta[i] * beta[j] + gamma[i] * gamma[j]) / (4.0 * area);
        builder[a][b] += A_loc[i][j];
      }
    }
  }

  //Boundary conditions (Dirichlet)
  const auto& on_boundary = mesh.on_boundary;

  for (std::size_t i = 0; i < N; i++) {
    if (on_boundary[i]) {
      B[i] = 0.0;
      for (auto& [j, value] : builder[i]) {
        value = 0.0;
        builder[j][i] = 0.0;
      }
      builder[i][i] = 1.0;
    }
  }
  auto A = builder.build();
  
  //done with AI
  //solving A z = B via sparse LU decomposition
  auto LU = hdnum::sparseLUDecomposition(A);
  z = hdnum::sparseLUSolver(LU, B);

  //writing solution for ParaView
  const std::string output = argc > 2 ? argv[2] : "results/squaresolution.vtk";
  fem::write_vtk(output, mesh, z);
  std::cout << "Solution written to " << output << "\n";
}
