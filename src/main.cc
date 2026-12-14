#include <cmath>       
#include <iostream>    
#include <numbers>     
#include <algorithm>
#include <functional>
#include <optional>
#include <memory>
#include "fem/mesh_reader.hh" // reads a .msh file and fills a Mesh object (defined in mesh.hh) for us to use here
#include "fem/vtk_writer.hh" // writes the solution into a .vtk file for the visualization in ParaView
#include "hdnum.hh"


// Notes:
// 1. In order to compile this file, use "cmake --build build" (after cloning, run "cmake -S . -B build" once before)
// 2. In order to run the program, use "./build/fem2d meshes/l_shape_highres.msh results/l_shape.vtk"
//    Note that the assembly takes 7ms while solving needs around 19s (i9-13900KF, though the LU decomposition only runs on a single core),
//    which is why we would need an optimized solver
// 3. In order to view the results in ParaView, use "paraview results/*.vtk"


// to do: instead of double x, use hdnum types, and use auto instead of double as an argument - assume input has operator[], pass in hdnum vectors

// Part 0: Example functions: source term f, boundary values g and the exact solution u_exact (with -Δu = f, used for the error comparison)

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

// d) Then, define f = - Δu(x, y) = - (p''(x) * p(y) + p(x) * p''(y))
auto f_lshape = [](double x, double y) {
  return -(p_second(x) * p(y) + p(x) * p_second(y));
};

// 0.4) Fourth example to test homogenous mixed homogenous boundary conditions on a square domain
const auto u_square_mixed_zero_flux = [](double x, double) {
  return std::sin(std::numbers::pi * x / 2.0);
};
const auto f_square_mixed_zero_flux = [](double x, double y) {
  return (std::numbers::pi * std::numbers::pi / 4.0) *
         u_square_mixed_zero_flux(x, y);
};
const auto g_square_mixed_zero_flux = [](double, double) { return 0.0; };
const auto h_square_mixed_zero_flux = [](double, double) { return 0.0; };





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
  const auto& on_boundary_dirichlet = mesh.on_boundary_dirichlet;
  const auto& on_boundary_neumann = mesh.on_boundary_neumann;


  
// Part 2: Enter f, g and K here in this Code. K can become variable as we assess it with the quadrature points
  auto f = f_square_mixed_zero_flux;
  auto g = g_square_mixed_zero_flux;
  std::optional<std::function<double(double, double)>> u_exact = u_square_mixed_zero_flux;    // exact solution for the error comparison; if unknown, write u_exact = std::nullopt;
  auto K = [](double, double) { return 1.0; };      // diffusion coefficient K for -∇·(K(x) ∇u(x)) = f, here set as 1



// Part 3: Prepare the matrix implementation: (1) Reference element, (2) shape functions and (3) quadrature on the reference element

  // 3.1) Check: Output the number of points and triangles to check that the mesh was read correctly
  std::cout << points.size() << " points, " << triangles.size() << " triangles\n";

  // to do: remove 3.2
  // 3.2) Create a reference triangle "T_reference" with normalized corners (0, 0), (1, 0) and (0, 1) - our fixed reference element
  const hdnum::DenseMatrix<double> T_reference = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};

  // 3.3) Create the shape functions as planes: phi_0, phi_1 and phi_2
  auto phi_0 = [](const auto& x) { return 1.0 - x[0] - x[1]; };
  auto phi_1 = [](const auto& x) { return x[0]; };
  auto phi_2 = [](const auto& x) { return x[1]; };
  // all three are lambda functions (therefore auto) and return the value of the plane at a point x of T_reference

  // to do: remove 3.4
  // 3.4) Check: Each plane should be 1 at its own corner and 0 at the other two
  const bool phi_0_works = phi_0(T_reference[0]) == 1.0 && phi_0(T_reference[1]) == 0.0 && phi_0(T_reference[2]) == 0.0;     // Does phi_0 work?
  const bool phi_1_works = phi_1(T_reference[0]) == 0.0 && phi_1(T_reference[1]) == 1.0 && phi_1(T_reference[2]) == 0.0;     // Does phi_1 work?
  const bool phi_2_works = phi_2(T_reference[0]) == 0.0 && phi_2(T_reference[1]) == 0.0 && phi_2(T_reference[2]) == 1.0;     // Does phi_2 work?
  if (!(phi_0_works && phi_1_works && phi_2_works)) {
    std::cerr << "Shape functions are wrong: each one must be 1 at its own corner and 0 at the other two\n";
    return 1;
  }

  // to do: gradients on vectors as they need to be trasnformed with the jacobian, and we want do do that with matrix and vectors / hdnum operators
  // 3.5) Using our three phi values, we define their gradients: (mathematically they are constant vectors)
  const hdnum::DenseMatrix<double> Gradients = {{-1.0, -1.0},   // gradient of phi_0 = 1 - x_0 - x_1
                                                 { 1.0,  0.0},   // gradient of phi_1 = x_0
                                                 { 0.0,  1.0}};  // gradient of phi_2 = x_1

  // 3.6) Quadrature on the reference element: 
  // The program can't calculate the integral of an arbitrary f exactly, so we need to approximate the integral calculation using sums

    // a) Define the three quadrature points and their weights
    // to do: quadrature points as vectors, not as DenseMatrix
    const hdnum::DenseMatrix<double> x_hat = {{1.0 / 6.0, 1.0 / 6.0}, {2.0 / 3.0, 1.0 / 6.0}, {1.0 / 6.0, 2.0 / 3.0}};     // x_hat collects the points
    const hdnum::Vector<double> w = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};      // w collects the weights

    // To do: quadrature points as the outher most loop -> omit this integral as seperate function and do it with a loop instead
    // b) Define the integral approximation: It is exact for polynomials up to degree 2
    const std::size_t n_quad = x_hat.rowsize();
    auto approximate_integral = [&w, n_quad](const hdnum::Vector<double>& values) {
      double sum = 0.0;
      for (std::size_t q = 0; q < n_quad; q++)
        sum += w[q] * values[q];
      return sum;
    };



// Part 4: Element assembly loop

  // 4.1) Pre-evaluate the shape functions at the quadrature points: Phi[i][j] = phi_i(x_hat^j)
  hdnum::DenseMatrix<double> Phi(3, n_quad);
  for (std::size_t q = 0; q < n_quad; q++) {
    Phi[0][q] = phi_0(x_hat[q]);
    Phi[1][q] = phi_1(x_hat[q]);
    Phi[2][q] = phi_2(x_hat[q]);
  }

  // 4.2) Initialize A = 0 and b = 0 for Az = b: That's our linear system which is going to approximate the solution of -∇·(K(x) ∇u(x)) = f
  
  const std::size_t N = points.size();      // N counts and stores the number of points of the mesh

  hdnum::SparseMatrix<double>::builder builder(N, N);      // SparseMatrix is an N x N matrix which only stores the values not equal to zero
  
  // Initialize the SparseMatrix for all non-zero elements:
  for (const auto& T : triangles)     
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        builder.addEntry(T[i], T[j]);
  
  auto A = builder.build();     // starts the building process; builder is a class from hdnum
  
  hdnum::Vector<double> b(N, 0.0);      // b is initialized with 0
  hdnum::Vector<double> z(N, 0.0);      // z is initialized with 0

  // 4.3) Loop over all elements k = 0, ..., m-1
  for (const auto& T : triangles) {
    
    // a) Extract the global coordinates of the corners of the element. T contains the global indices g(k,0), g(k,1), g(k,2)
    const auto& y0 = points[T[0]];      // y^0 = x^{ g(k, 0) }
    const auto& y1 = points[T[1]];      // y^1 = x^{ g(k, 1) }
    const auto& y2 = points[T[2]];      // y^2 = x^{ g(k, 2) }

    // b) map from the reference triangle to the real one: mu_T(x_hat) = B_T x_hat + b_T
    const hdnum::DenseMatrix<double> B_T = {{y1[0] - y0[0], y2[0] - y0[0]},      // matrix B_T, its columns are the edges y^1 - y^0 and y^2 - y^0
                                            {y1[1] - y0[1], y2[1] - y0[1]}};
    const hdnum::Vector<double> b_T = {y0[0], y0[1]};                          // vector b_T = y^0

    // c) Compute transposed inverse B_T^{-T} and determinant det B_T
    
      // c1) Compute the determinant of B_T
      const double detBT = B_T[0][0] * B_T[1][1] - B_T[0][1] * B_T[1][0];
      
      // c2) Additional necessity in the code implementation: The corners must be counter-clockwise, otherwise det(B_T)
      // is negative (and 0 for a degenerate triangle) -> This is checked here:
      if (detBT <= 0.0) {  
        std::cerr << "Triangle is degenerate or not counter-clockwise\n"; 
        return 1;
      }
      // c3) Compute transposed inverse, here for a 2x2 matrix:
      // For B = (a b; c d) we use the formula B^-T = 1/det(B) (d -c; -b a)
      const hdnum::DenseMatrix<double> B_T_transposed_inverse = {{ B_T[1][1] / detBT, -B_T[1][0] / detBT},
                                                                 {-B_T[0][1] / detBT,  B_T[0][0] / detBT}};

    // d) Transform the gradients and the quadrature points to the real triangle

      // d1) For each i: compute G_i = B_T^-T · Ĝ_i, where Ĝ_i is row i of Gradients
      std::vector<hdnum::Vector<double>> TransformedGradients(3, hdnum::Vector<double>(2));
      
      for (int i = 0; i < 3; i++) {
        const hdnum::Vector<double> G_hat = {Gradients[i][0], Gradients[i][1]};   // to do: directly store as std::vectors of hdnum
        B_T_transposed_inverse.mv(TransformedGradients[i], G_hat);    // to do: use overloaded operators and then matrix * vectors -> hdnum function
      }

      // d2) Map the quadrature points into the real triangle using x_q = B_T x_hat_q + b_T, 
      // and store them in x_real (see e) and f))
      hdnum::DenseMatrix<double> x_real(n_quad, 2);
    
      // to do: again rewrite with hdnum operators, as in B times (x + b)
      // prepare code for expression overload x = (a * y) + (b * z)
      for (std::size_t q = 0; q < n_quad; q++) {
        const hdnum::Vector<double> xq_hat = {x_hat[q][0], x_hat[q][1]};
        hdnum::Vector<double> xq(2);
        B_T.mv(xq, xq_hat);
        xq += b_T;
        x_real[q][0] = xq[0];
        x_real[q][1] = xq[1];
      }

    // e) Compute entries of the element stiffness matrix: 
    
      // e1) The results are stored in a 3x3 matrix E
      hdnum::DenseMatrix<double> E(3, 3, 0.0);

      // e2) We sum over the quadrature points: E_ij = sum_q w_q K(x_q) (G_i · G_j) det(B_T), 
      // using the hdnum scalar product G_i * G_j
      for (std::size_t q = 0; q < n_quad; q++) {
        const double K_q = K(x_real[q][0], x_real[q][1]);
        
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            E[i][j] += w[q] * K_q * (TransformedGradients[i] * TransformedGradients[j]) * detBT;
      }

    // f) Compute contributions to right hand side vector:    
    
      // f1) Evaluate f at the mapped quadrature points x_real from d2)
      hdnum::Vector<double> f_q(n_quad);
      for (std::size_t q = 0; q < n_quad; q++)
        f_q[q] = f(x_real[q][0], x_real[q][1]);

      // f2) Now we approximate the integral of f * phi_i times det(B_T).
      // We use the formula r_i = sum_j w_j f(mu_T(x_hat^j)) Phi_ij det(B_T)
      hdnum::Vector<double> r(3);

      for (int i = 0; i < 3; i++) {
        hdnum::Vector<double> values(n_quad);
        // to do: inner loops don't work for non-linear quadrature points with new jacobian
        // -> change to outher most loop
        for (std::size_t q = 0; q < n_quad; q++)
          values[q] = f_q[q] * Phi[i][q];

        r[i] = approximate_integral(values) * detBT;      // using approximate_integral() from 3.6 b)
      }

    // g) Scatter element contributions to the (global) matrix and right hand side
    for (int i = 0; i < 3; i++) {
      b[T[i]] += r[i];
      
      for (int j = 0; j < 3; j++)
        A.get(T[i], T[j]) += E[i][j];
    }
  }

  // 4.4) Dirichlet boundary condition u = g: For every point i on the boundary, we take the SparseMatrix A 
  // and replace the respective equation by z_i = g(x_i)

  for (auto row = A.begin(); row != A.end(); ++row) {
    const std::size_t i = row.index();
    
    if (on_boundary_dirichlet[i]) {
      b[i] = g(points[i][0], points[i][1]);         // right hand side of the new equation z_i = g(x_i)
      for (auto entry = row.begin(); entry != row.end(); ++entry) {   // go through all entries a_ij of row i that are not zero
        const std::size_t j = entry.index();
        if (j != i) b[j] -= A.get(j, i) * b[i];     // move the known value a_ji * g(x_i) to the right hand side of equation j ...
        entry.value() = 0.0;                        // set a_ij = 0 (row i) ...
        A.get(j, i) = 0.0;                          // ... and a_ji = 0 (column i), so that A stays symmetric
      }                                             //     ... which is why we can set a_ji = 0 without changing the solution
      A.get(i, i) = 1.0;                            // a_ii = 1, so row i now reads 1 * z_i = g(x_i)
    }
  }


// Part 5: Solve the linear system. Done with AI   

  // 5.1) solving A z = b with the conjugate gradient method (CG) from hdnum, preconditioned with Jacobi (diagonal of A).
  // CG improves z step by step and only needs matrix-vector products, which are cheap for a sparse matrix.
  // It stops after at most 10000 steps or when the residual b - A z has dropped to 1e-10 of its initial size.
  auto A_ptr = std::make_shared<hdnum::SparseMatrix<double>>(A);
  auto jacobi = std::make_shared<hdnum::Jacobi<hdnum::SparseMatrix<double>>>(A_ptr);
  hdnum::PCG<hdnum::SparseMatrix<double>> solver(A_ptr, jacobi, 10000, 1e-10);
  solver.apply(b, z);
  std::cout << "CG finished after " << solver.getDefects().size() << " iterations\n";

  // 5.2) writing solution for ParaView
  const std::string output = argc > 2 ? argv[2] : "results/solution.vtk";
  fem::write_vtk(output, mesh, z);
  std::cout << "Solution written to " << output << "\n";

  // 5.3) If the exact solution is known, compare it with z at every mesh point and print the largest difference
  if (u_exact) {
    hdnum::Vector<double> errors(mesh.points.size(), 0.0);
    hdnum::Vector<double> exact_solution(mesh.points.size(), 0.0);
    double max_error = 0.0;
    for (std::size_t i = 0; i < N; i++) {
      exact_solution[i] = (*u_exact)(points[i][0], points[i][1]);
      errors[i] = std::abs(z[i] - exact_solution[i]);
      max_error = std::max(max_error, errors[i]);
    }
    std::cout << "Maximum error at the mesh points: " << max_error << "\n";
    fem::write_vtk("results/error.vtk", mesh, errors);
    std::cout << "Error written to results/error.vtk\n";
    fem::write_vtk("results/exact_solution.vtk", mesh, exact_solution);
    std::cout << "Exact solution written to results/exact_solution.vtk\n";
    
  }
}
