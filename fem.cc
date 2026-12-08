// P1 finite element method for  -div(K grad u) = f  in Omega,  u = g on the boundary.
// Follows "Minimal Finite Element Formulation" (P. Bastian); see README.md.

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

#include "hdnum.hh"
#include "gmsh_reader.hh"

// Problem data. Example: u(x) = 1 - x0^2 - x1^2, so -div(grad u) = 4.
// The exact solution is known, so we use it as boundary value g and to measure the error.
// (Another example: u = sin(pi x0) sin(pi x1), f = 2 pi^2 sin(pi x0) sin(pi x1), with pi = std::numbers::pi from <numbers>, C++20.)
double K(double x0, double x1)
{
    return 1.0;
}

double f(double x0, double x1)
{
    return 4.0;
}

double u_exact(double x0, double x1)
{
    return 1.0 - x0 * x0 - x1 * x1;
}

double g(double x0, double x1)
{
    return u_exact(x0, x1);
}

int main(int argc, char** argv)
{
    // Mesh: vertices X[i] and local-to-global numbering g[k][p] = g(k,p)
    std::string filename = "square.msh";
    if (argc > 1)
        filename = argv[1];
    Mesh mesh = read_mesh(filename);
    int n = mesh.X.size();  // number of vertices
    int m = mesh.g.size();  // number of triangles

    // Quadrature points xhat^j (one per row) and weights w_j
    hdnum::DenseMatrix<double> xhat = {{1.0 / 6.0, 1.0 / 6.0},
                                       {2.0 / 3.0, 1.0 / 6.0},
                                       {1.0 / 6.0, 2.0 / 3.0}};
    hdnum::Vector<double> w = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};
    int nq = w.size();  // number of quadrature points

    // Step 1: Phihat[i][j] = phihat_i(xhat^j),  Ghat[i] = grad phihat_i
    hdnum::DenseMatrix<double> Phihat(3, nq);
    for (int j = 0; j < nq; j++)
    {
        Phihat[0][j] = 1.0 - xhat[j][0] - xhat[j][1];
        Phihat[1][j] = xhat[j][0];
        Phihat[2][j] = xhat[j][1];
    }
    hdnum::Vector<double> Ghat[3] = {{-1.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}};

    // Step 2: A = 0, b = 0
    // A is sparse: a_ij can only be nonzero if vertices i and j share a triangle.
    // First we tell HDNUM where these entries are, then we build the matrix.
    hdnum::SparseMatrix<double>::builder pattern(n, n);
    for (int k = 0; k < m; k++)
        for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
                pattern.addEntry(mesh.g[k][p], mesh.g[k][q]);
    hdnum::SparseMatrix<double> A = pattern.build();
    hdnum::Vector<double> b(n, 0.0);

    // Step 3: loop over all elements
    for (int k = 0; k < m; k++)
    {
        // Step 3a: corners y^0, y^1, y^2
        hdnum::Vector<double> y0 = {mesh.X[mesh.g[k][0]][0], mesh.X[mesh.g[k][0]][1]};
        hdnum::Vector<double> y1 = {mesh.X[mesh.g[k][1]][0], mesh.X[mesh.g[k][1]][1]};
        hdnum::Vector<double> y2 = {mesh.X[mesh.g[k][2]][0], mesh.X[mesh.g[k][2]][1]};

        // Step 3c: B_T and b_T of the map mu_T(xhat) = B_T xhat + b_T
        hdnum::DenseMatrix<double> B = {{y1[0] - y0[0], y2[0] - y0[0]},
                                        {y1[1] - y0[1], y2[1] - y0[1]}};
        hdnum::Vector<double> bT = y0;

        // Step 3d: det B_T and B_T^{-T}
        double detB = B[0][0] * B[1][1] - B[0][1] * B[1][0];
        hdnum::DenseMatrix<double> BinvT = {{ B[1][1] / detB, -B[1][0] / detB},
                                            {-B[0][1] / detB,  B[0][0] / detB}};

        // Step 3e: G_i = B_T^{-T} Ghat_i
        hdnum::Vector<double> G[3];
        for (int i = 0; i < 3; i++)
            G[i] = BinvT * Ghat[i];

        // Quadrature points mapped to the triangle: x^j = mu_T(xhat^j) = B_T xhat^j + b_T
        hdnum::Vector<double> x[3];
        for (int j = 0; j < nq; j++)
        {
            hdnum::Vector<double> xhat_j = {xhat[j][0], xhat[j][1]};
            x[j] = B * xhat_j;
            x[j] += bT;
        }

        // Step 3b + 3f: E[i][j] = sum_q w_q K(x^q) (G_i . G_j) det B_T
        // (K is evaluated at the quadrature points, so it may vary inside the triangle.
        //  For constant K this equals K (G_i . G_j) det B_T / 2 from the handout.)
        hdnum::DenseMatrix<double> E(3, 3, 0.0);
        for (int q = 0; q < nq; q++)
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    E[i][j] += w[q] * K(x[q][0], x[q][1]) * (G[i] * G[j]) * detB;

        // Step 3g: r[i] = sum_j w_j f(mu_T(xhat^j)) Phihat[i][j] det B_T
        hdnum::Vector<double> r(3, 0.0);
        for (int j = 0; j < nq; j++)
            for (int i = 0; i < 3; i++)
                r[i] += w[j] * f(x[j][0], x[j][1]) * Phihat[i][j] * detB;

        // Step 3h: scatter into A and b
        for (int i = 0; i < 3; i++)
        {
            b[mesh.g[k][i]] += r[i];
            for (int j = 0; j < 3; j++)
                A.get(mesh.g[k][i], mesh.g[k][j]) += E[i][j];
        }
    }

    // Boundary condition u = g: for each boundary vertex i, replace equation i by z_i = g(x^i).
    // We go through the rows of A and, in row i, through its nonzero entries only.
    for (auto row = A.begin(); row != A.end(); ++row)
    {
        int i = row.index();
        if (mesh.boundary[i])
        {
            for (auto entry = row.begin(); entry != row.end(); ++entry)
                entry.value() = 0.0;
            A.get(i, i) = 1.0;
            b[i] = g(mesh.X[i][0], mesh.X[i][1]);
        }
    }

    // Solve A z = b with a sparse LU decomposition
    hdnum::SparseMatrix<double> LU = hdnum::sparseLUDecomposition(A);
    hdnum::Vector<double> z = hdnum::sparseLUSolver(LU, b);

    // Error: largest difference between z_i and the exact solution at the vertices
    double max_error = 0.0;
    for (int i = 0; i < n; i++)
    {
        double error = std::abs(z[i] - u_exact(mesh.X[i][0], mesh.X[i][1]));
        if (error > max_error)
            max_error = error;
    }
    std::cout << n << " vertices, " << m << " triangles" << std::endl;
    std::cout << "maximum error at the vertices: " << max_error << std::endl;

    // Output: mesh and solution in solution.vtk (for ParaView)
    std::ofstream vtk("solution.vtk");
    vtk << "# vtk DataFile Version 3.0\nP1 solution\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    vtk << "POINTS " << n << " double\n";
    for (int i = 0; i < n; i++)
        vtk << mesh.X[i][0] << " " << mesh.X[i][1] << " 0\n";
    vtk << "CELLS " << m << " " << 4 * m << "\n";
    for (int k = 0; k < m; k++)
        vtk << "3 " << mesh.g[k][0] << " " << mesh.g[k][1] << " " << mesh.g[k][2] << "\n";
    vtk << "CELL_TYPES " << m << "\n";
    for (int k = 0; k < m; k++)
        vtk << "5\n";
    vtk << "POINT_DATA " << n << "\nSCALARS u double 1\nLOOKUP_TABLE default\n";
    for (int i = 0; i < n; i++)
        vtk << z[i] << "\n";
    std::cout << "solution written to solution.vtk" << std::endl;

    return 0;
}
