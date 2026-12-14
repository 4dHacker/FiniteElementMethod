#include <iostream>
#include <memory>
#include <stdexcept>
#include <cmath>

#include "fem/simulation.hh"
#include "hdnum.hh"

hdnum::Vector<double> fem::solve(const Mesh& mesh, const Problem& problem) {
  const auto& points = mesh.points;
  const auto& triangles = mesh.triangles;
  const auto& on_boundary = mesh.on_boundary;
  const auto& on_boundary_dirichlet = mesh.on_boundary_dirichlet;
  const auto& on_boundary_neumann = mesh.on_boundary_neumann;
  const auto& f = problem.f;
  const auto& g = problem.g;
  const auto& K = problem.K;
  const auto& h = problem.h;

// Part 3: Prepare the matrix implementation: (1) Reference element, (2) shape functions and (3) quadrature on the reference element

  // 3.1) Check: Output the number of points and triangles to check that the mesh was read correctly
  std::cout << points.size() << " points, " << triangles.size() << " triangles\n";

  // 3.2) Create a reference triangle "T_reference" with normalized corners (0, 0), (1, 0) and (0, 1) - our fixed reference element
  const hdnum::DenseMatrix<double> T_reference = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};

  // 3.3) Create the shape functions as planes: phi_0, phi_1 and phi_2
  auto phi_0 = [](const auto& x) { return 1.0 - x[0] - x[1]; };
  auto phi_1 = [](const auto& x) { return x[0]; };
  auto phi_2 = [](const auto& x) { return x[1]; };
  // all three are lambda functions (therefore auto) and return the value of the plane at a point x of T_reference


  // 3.4) Check: Each plane should be 1 at its own corner and 0 at the other two
  const bool phi_0_works = phi_0(T_reference[0]) == 1.0 && phi_0(T_reference[1]) == 0.0 && phi_0(T_reference[2]) == 0.0;     // Does phi_0 work?
  const bool phi_1_works = phi_1(T_reference[0]) == 0.0 && phi_1(T_reference[1]) == 1.0 && phi_1(T_reference[2]) == 0.0;     // Does phi_1 work?
  const bool phi_2_works = phi_2(T_reference[0]) == 0.0 && phi_2(T_reference[1]) == 0.0 && phi_2(T_reference[2]) == 1.0;     // Does phi_2 work?
  if (!(phi_0_works && phi_1_works && phi_2_works)) {
    throw std::runtime_error("Shape functions are wrong: each one must be 1 at its own corner and 0 at the other two");
  }

  // 3.5) Using our three phi values, we define their gradients: (mathematically they are constant vectors)
  const hdnum::DenseMatrix<double> Gradients = {{-1.0, -1.0},   // gradient of phi_0 = 1 - x_0 - x_1
                                                 { 1.0,  0.0},   // gradient of phi_1 = x_0
                                                 { 0.0,  1.0}};  // gradient of phi_2 = x_1

  // 3.6) Quadrature on the reference element: 
  // The program can't calculate the integral of an arbitrary f exactly, so we need to approximate the integral calculation using sums

    // a) Define the three quadrature points and their weights
    const hdnum::DenseMatrix<double> x_hat = {{1.0 / 6.0, 1.0 / 6.0}, {2.0 / 3.0, 1.0 / 6.0}, {1.0 / 6.0, 2.0 / 3.0}};     // x_hat collects the points
    const hdnum::Vector<double> w = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};      // w collects the weights

    // b) Define the integral approximation: It is exact for polynomials up to degree 2
    const std::size_t n_quad = x_hat.rowsize();
    auto approximate_integral = [&w](hdnum::Vector<double>& values) {
      return w * values;
    };

//quadratuture point as outermost point. Ommit integral as abstraction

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
        throw std::runtime_error("Triangle is degenerate or not counter-clockwise");
      }
      // c3) Compute transposed inverse, here for a 2x2 matrix:
      // For B = (a b; c d) we use the formula B^-T = 1/det(B) (d -c; -b a)
      const hdnum::DenseMatrix<double> B_T_transposed_inverse = {{ B_T[1][1] / detBT, -B_T[1][0] / detBT},
                                                                 {-B_T[0][1] / detBT,  B_T[0][0] / detBT}};

    // d) Transform the gradients and the quadrature points to the real triangle

      // d1) For each i: compute G_i = B_T^-T · Ĝ_i, where Ĝ_i is row i of Gradients
      std::vector<hdnum::Vector<double>> TransformedGradients(3, hdnum::Vector<double>(2));
      
      for (int i = 0; i < 3; i++) {
        const hdnum::Vector<double> G_hat = {Gradients[i][0], Gradients[i][1]};
        B_T_transposed_inverse.mv(TransformedGradients[i], G_hat);
      }

      // d2) Map the quadrature points into the real triangle using x_q = B_T x_hat_q + b_T, 
      // and store them in x_real (see e) and f))
      hdnum::DenseMatrix<double> x_real(n_quad, 2);
    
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

  // Neumann data contributes the boundary integral ∫_ΓN h v ds.
  constexpr double inv_sqrt_three = 0.57735026918962576451;
  for (const auto& edge : mesh.neumann_edges) {
    const auto& y0 = points[edge[0]];
    const auto& y1 = points[edge[1]];
    const double dx = y1[0] - y0[0];
    const double dy = y1[1] - y0[1];
    const double edge_length = std::hypot(dx, dy);

    for (const double t : {0.5 * (1.0 - inv_sqrt_three),
                           0.5 * (1.0 + inv_sqrt_three)}) {
      const double x = (1.0 - t) * y0[0] + t * y1[0];
      const double y = (1.0 - t) * y0[1] + t * y1[1];
      const double contribution = 0.5 * edge_length * h(x, y);
      b[edge[0]] += contribution * (1.0 - t);
      b[edge[1]] += contribution * t;
    }
  }

  // 4.4) Dirichlet boundary condition u = g: For every point i on the boundary, we take the SparseMatrix A 
  // and replace the respective equation by z_i = g(x_i)

  for (auto row = A.begin(); row != A.end(); ++row) {
    const std::size_t i = row.index();
    
    if (on_boundary_dirichlet[i]) {
      b[i] = 0;// g(points[i][0], points[i][1]);         // right hand side of the new equation z_i = g(x_i)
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
  for (std::size_t i = 0; i < mesh.on_boundary.size(); ++i) {
    std::cout << "Point " << i << " boundary: " << mesh.on_boundary[i] << " dirichlet: " << mesh.on_boundary_dirichlet[i] << " neumann: " << mesh.on_boundary_neumann[i] << "\n";
  }

  return z;
}