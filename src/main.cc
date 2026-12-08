#include <cmath>       
#include <iostream>    
#include <numbers>     
#include <algorithm>
#include <functional>
#include <optional>
#include "fem/mesh_reader.hh" // reads a .msh file and fills a Mesh object (defined in mesh.hh) for us to use here
#include "fem/vtk_writer.hh" // writes the solution into a .vtk file for the visualization in ParaView
#include "hdnum.hh"


// Notes:
// 1. In order to compile this file, use "cmake --build build" (after cloning, run "cmake -S . -B build" once before)
// 2. In order to run the program, use "./build/fem2d meshes/l_shape_highres.msh results/l_shape.vtk"
//    Note that the assembly takes 7ms while solving needs around 19s (i9-13900KF, though the LU decomposition only runs on a single core),
//    which is why we would need an optimized solver
// 3. In order to view the results in ParaView, use "paraview results/*.vtk"

// To do: put quadrature points etc into a container
// Use sparsematrix.cc in fem2d/src



// Part 0: Example functions for f and the matching exact solutions u_exact (with -Δu = f, needed for the boundary condition and the error comparison)

  constexpr double pi = std::numbers::pi;

  // 0.1) First example, use with square.msh: f is a product of two sine functions -> the result should look like a hill with a square base
  auto f_square = [](double x, double y) { return 2.0 * pi * pi * std::sin(pi * x) * std::sin(pi * y); };
  auto u_square = [](double x, double y) { return std::sin(pi * x) * std::sin(pi * y); };
  auto g_square = u_square;

  // 0.2) Second example, use with disk.msh: here f(x, y) = 4 is a constant function -> the result should look like a rotationally symmetric dome
  auto f_disk = [](double, double) { return 4.0; };
  auto u_disk = [](double x, double y) { return 1.0 - x * x - y * y; };  
  auto g_disk = u_disk;

  // 0.3) Third example, use with l_shape.msh
  // f is the negative Laplacian of a polynomial. The domain is L-shaped in the xy-plane, but the result shows two hills and a valley:
  
    // a) Define p(t) = t * (1-t) * (t-1/2)
    const auto p = [](double t) { return t * (1.0 - t) * (t - 0.5); };
    
    // b) Define p''(t) = 3 - 6t 
    const auto p_second = [](double t) { return 3.0 - 6.0 * t; };
    
    // c) Let u(x, y) = p(x) * p(y)
    auto u_lshape = [](double x, double y) { return p(x) * p(y); };
    auto g_lshape = u_lshape;     // In this example, the boundary values g are taken from the exact solution u, but that's not a given

    std::optional<std::function<double(double, double)>> u_exact = u_lshape;    // exact solution for the error comparison; if unknown, write u_exact = std::nullopt;

    // d) Then, define f = - Δu(x, y) = - (p''(x) * p(y) + p(x) * p''(y))
    auto f_lshape = [](double x, double y) {
      return -(p_second(x) * p(y) + p(x) * p_second(y));
    };





int main(int argc, char** argv) {

// Part 1: Access the input and prepare the objects

  // a) Test whether the program has received a mesh file; if not, print how to use it and terminate
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " mesh.msh [output.vtk]\n";
    return 1;
  }

  // b) Use a function from mesh_reader.hh to read the mesh, then give its points and triangles short names
  const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
  const auto& points = mesh.points;
  const auto& triangles = mesh.triangles;
  const auto& on_boundary = mesh.on_boundary;      // on_boundary[i] is true if point i lies on the boundary
  


  
// Part 2: Enter f, g and K here in this Code. K can become variable as we assess it with the quadrature points
  auto f = f_lshape;
  auto g = g_lshape;
  std::optional<std::function<double(double, double)>> u_exact = u_lshape;    // If not using one of the examples from Part 0, then give the exact solution here
  auto K = [](double, double) { return 1.0; };      // diffusion coefficient K for -∇·(K(x) ∇u(x)) = f, here set as 1



// Part 3: Prepare the matrix implementation: (1) Reference element, (2) shape functions and (3) quadrature on the reference element

  // 3.1) Quick test: Output the number of points and triangles to check that the mesh was read correctly
  std::cout << points.size() << " points, " << triangles.size() << " triangles\n";

  // 3.2) Create a reference triangle "T_reference" with normalized corners (0, 0), (1, 0) and (0, 1) - our fixed reference element
  const hdnum::DenseMatrix<double> T_reference = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};

  // 3.3) Create the shape functions as planes: phi_0, phi_1 and phi_2
  auto phi_0 = [](const auto& x) { return 1.0 - x[0] - x[1]; };
  auto phi_1 = [](const auto& x) { return x[0]; };
  auto phi_2 = [](const auto& x) { return x[1]; };
  // all three are lambda functions (therefore auto) and return the value of the plane at a point x of T_reference, as in Prof. Bastian's documentation

  // 3.4) Before we continue, let's check whether everything is correct: Each plane should be 1 at its own corner and 0 at the other two
  const bool phi_0_works = phi_0(T_reference[0]) == 1.0 && phi_0(T_reference[1]) == 0.0 && phi_0(T_reference[2]) == 0.0;     // Does phi_0 work?
  const bool phi_1_works = phi_1(T_reference[0]) == 0.0 && phi_1(T_reference[1]) == 1.0 && phi_1(T_reference[2]) == 0.0;     // Does phi_1 work?
  const bool phi_2_works = phi_2(T_reference[0]) == 0.0 && phi_2(T_reference[1]) == 0.0 && phi_2(T_reference[2]) == 1.0;     // Does phi_2 work?
  if (!(phi_0_works && phi_1_works && phi_2_works)) {
    std::cerr << "Shape functions are wrong: each one must be 1 at its own corner and 0 at the other two\n";
    return 1;
  }

  // 3.5) Using our three phi values, we define their gradients: (mathematically they are constant vectors)
  const hdnum::DenseMatrix<double> Gradients = {{-1.0, -1.0},   // gradient of phi_0 = 1 - x_0 - x_1
                                                 { 1.0,  0.0},   // gradient of phi_1 = x_0
                                                 { 0.0,  1.0}};  // gradient of phi_2 = x_1

  // 3.6) Quadrature on the reference element: 
  // The program can't calculate the integral of an arbitrary f exactly, so we need to approximate the integral calculation using sums

    // a) First, define the three quadrature points and their weights
    const hdnum::DenseMatrix<double> x_hat = {{1.0 / 6.0, 1.0 / 6.0}, {2.0 / 3.0, 1.0 / 6.0}, {1.0 / 6.0, 2.0 / 3.0}};     // x_hat is an array and collects the points
    const hdnum::Vector<double> w = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};      // w is an array and collects the weights

    // b) Second, define the integral approximation: It is exact for polynomials up to degree 2
    const std::size_t n_quad = x_hat.rowsize();
    auto approximate_integral = [&w, n_quad](const double values[]) {
      double sum = 0.0;
      for (std::size_t q = 0; q < n_quad; q++)
        sum += w[q] * values[q];
      return sum;
    };

// to do: variable implementation in hdnum? hdnum vectors, not built in arrays (or arrays in general), initializers, constructors

// Part 4: The actual matrix implementation - Element assembly loop

  // 4.1) Pre-evaluate the shape functions at the quadrature points: Phi[i][j] = phi_i(x_hat^j)
  double Phi[3][3];
  for (int j = 0; j < 3; j++) {
    Phi[0][j] = phi_0(x_hat[j]);
    Phi[1][j] = phi_1(x_hat[j]);
    Phi[2][j] = phi_2(x_hat[j]);
  }

  // 4.2) Initialize A = 0 and b = 0 for Az = b, our linear system that approximates the solution of -∇·(K(x) ∇u(x)) = f
  const std::size_t N = points.size();      // N counts and stores the number of points of the mesh
  hdnum::SparseMatrix<double>::builder builder(N, N);      // SparseMatrix is an N x N matrix which only stores the values not equal to zero
  hdnum::Vector<double> b(N, 0.0);      // b is initialized with 0
  hdnum::Vector<double> z(N, 0.0);      // z is initialized with 0

  // 4.3) Loop over all elements k = 0, ..., m-1
  for (const auto& T : triangles) {
    
    // a) Extract the global coordinates of the corners of the element. T contains the global indices g(k,0), g(k,1), g(k,2)
    const auto& y0 = points[T[0]];      // y^0 = x^{ g(k, 0) }
    const auto& y1 = points[T[1]];      // y^1 = x^{ g(k, 1) }
    const auto& y2 = points[T[2]];      // y^2 = x^{ g(k, 2) }

    // b) Compute center of the element...
    const double c[2] = {(y0[0] + y1[0] + y2[0]) / 3.0, (y0[1] + y1[1] + y2[1]) / 3.0};
    
    // ... and evaluate diffusion coefficient K_c = K(c)
    const double K_c = K(c[0], c[1]);

    // c) map from the reference triangle to the real one: mu_T(x_hat) = B_T x_hat + b_T
    const double B_T[2][2] = {{y1[0] - y0[0], y2[0] - y0[0]},      // matrix B_T, its columns are the edges y^1 - y^0 and y^2 - y^0
                              {y1[1] - y0[1], y2[1] - y0[1]}};
    const double b_T[2] = {y0[0], y0[1]};                          // vector b_T = y^0, stored as an array

    // d) Compute transposed inverse B_T^{-T} and determinant det B_T
    
      // d1) Compute the determinant of B_T
      const double detBT = B_T[0][0] * B_T[1][1] - B_T[0][1] * B_T[1][0];
      
      // d2) Additional necessity in the code implementation: The corners must be counter-clockwise, otherwise det(B_T)
      // is negative (and 0 for a degenerate triangle) -> This is checked here:
      if (detBT <= 0.0) {  
        std::cerr << "Triangle is degenerate or not counter-clockwise\n"; 
        return 1;
      }
      //to do:  use dense matrix from hdnum to seperate it from sparse matrix, then a times x
      // d3) Compute transposed inverse, here for a 2x2 matrix:
      // For B = (a b; c d) we use the formula B^-T = 1/det(B) (d -c; -b a)
      const double B_T_transposed_inverse[2][2] = {{ B_T[1][1] / detBT, -B_T[1][0] / detBT},
                                                   {-B_T[0][1] / detBT,  B_T[0][0] / detBT}};

    // e) Compute transformed gradients and save the results in an array:  
    const double TransformedGradients[3][2] = {

      // G_0 = B_T^-T · Ĝ_0
      {B_T_transposed_inverse[0][0] * Gradients[0][0] + B_T_transposed_inverse[0][1] * Gradients[0][1], 
        B_T_transposed_inverse[1][0] * Gradients[0][0] + B_T_transposed_inverse[1][1] * Gradients[0][1]},
      
      // G_1 = B_T^-T · Ĝ_1
      {B_T_transposed_inverse[0][0] * Gradients[1][0] + B_T_transposed_inverse[0][1] * Gradients[1][1], 
        B_T_transposed_inverse[1][0] * Gradients[1][0] + B_T_transposed_inverse[1][1] * Gradients[1][1]},
      
      // G_2 = B_T^-T · Ĝ_2
      {B_T_transposed_inverse[0][0] * Gradients[2][0] + B_T_transposed_inverse[0][1] * Gradients[2][1], 
        B_T_transposed_inverse[1][0] * Gradients[2][0] + B_T_transposed_inverse[1][1] * Gradients[2][1]}};

    // f) Compute entries of the element stiffness matrix: 
    
      // f1) The results are stored in an array
      double E[3][3];     
      
      // to do: use scalar product from hdnum
      // to do: have in a loop that goes over quadrature points and make gradients more general, not just
      // for this constant case, diffusion coefficient also could be variable, so evaluate
      // everything with quadrature points; local stiffness matrix in the end

      // f2) We use the formula E_ij = K (G_i · G_j) det(B_T) / 2 and implement it using a for-loop
      for (int i = 0; i < 3; i++)     
        for (int j = 0; j < 3; j++)
          E[i][j] = K_c * (TransformedGradients[i][0] * TransformedGradients[j][0] 
                          + TransformedGradients[i][1] * TransformedGradients[j][1]) 
                    * detBT / 2.0;

    // g) Compute contributions to right hand side vector:    
    
      // g1) Map the three quadrature points x_hat^j into the real triangle and evaluate f there. 
      // We use the formula mu_T(x_hat^j) = B_T x_hat^j + b_T
      double f_q[3];
      for (int j = 0; j < 3; j++) {
        const double xq = B_T[0][0] * x_hat[j][0] + B_T[0][1] * x_hat[j][1] + b_T[0];
        const double yq = B_T[1][0] * x_hat[j][0] + B_T[1][1] * x_hat[j][1] + b_T[1];
        f_q[j] = f(xq, yq);
      }

      // g2) Now we approximate the integral of f * phi_i times det(B_T).
      // We use the formula r_i = sum_j w_j f(mu_T(x_hat^j)) Phi_ij det(B_T)
      double r[3];
      for (int i = 0; i < 3; i++) {
        const double values[3] = {f_q[0] * Phi[i][0], f_q[1] * Phi[i][1], f_q[2] * Phi[i][2]};
        r[i] = approximate_integral(values) * detBT;      // using approximate_integral() from 3.f2)
      }

    // To do: First build matrix, then access matrix with operator brackets
    // h) Scatter element contributions to the (global) matrix and right hand side
    for (int i = 0; i < 3; i++) {
      b[T[i]] += r[i];
      for (int j = 0; j < 3; j++)
        builder[T[i]][T[j]] += E[i][j];
    }
  }

  // 4.4) Bonus: Dirichlet boundary condition u = 0: For every point i on the boundary, we replace its equation by z_i = 0

  // To do: Won't be necessary when matrix has been built, loop over rows of matrix and columns 
  for (std::size_t i = 0; i < N; i++) {
    if (on_boundary[i]) {
      b[i] = g(points[i][0], points[i][1]);         // right hand side of the new equation z_i = 0
      // To do: Replaced by matrix (and only over non zero elements) -> also, we loop over row and matrix gives index instead of us using indices manually
      // To do: Use sparse matrix example
      for (auto& [j, value] : builder[i]) {         // go through all entries a_ij of row i that are not zero
        if (j != i) b[j] -= builder[j][i] * b[i];
        value = 0.0;                                // set a_ij = 0 (row i) ...
        builder[j][i] = 0.0;                        // ... and a_ji = 0 (column i), so that A stays symmetric.
      }                                             //     This is allowed, because z_i = 0 contributes nothing to the other equations anyway
      builder[i][i] = 1.0;                          // a_ii = 1, so row i now reads 1 * z_i = 0
    }
  }

  // 4.5) Build the final sparse matrix A from the collected entries
  auto A = builder.build();


// Part 5: Solve the linear system. Done with AI   

  // 5.1) solving A z = b via sparse LU decomposition
  auto LU = hdnum::sparseLUDecomposition(A);
  z = hdnum::sparseLUSolver(LU, b);

  // 5.2) writing solution for ParaView
  const std::string output = argc > 2 ? argv[2] : "results/squaresolution.vtk";
  fem::write_vtk(output, mesh, z);
  std::cout << "Solution written to " << output << "\n";

  if (u_exact) {
    double max_error = 0.0;
    for (std::size_t i = 0; i < N; i++)
      max_error = std::max(max_error, std::abs(z[i] - (*u_exact)(points[i][0], points[i][1])));
    std::cout << "Maximum error at the mesh points: " << max_error << "\n";
  }
}
