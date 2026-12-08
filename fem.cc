// P1 finite element method for  -div(K grad u) = f  in Omega,  u = 0 on the boundary.
// Follows "Minimal Finite Element Formulation" (P. Bastian); see README.md.

#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "hdnum.hh"
#include "gmsh_reader.hh"

// Problem data: diffusion coefficient K(x) and right hand side f(x)
double K(double x0, double x1)
{
    return 1.0;
}

double f(double x0, double x1)
{
    return 1.0;
}

int main(int argc, char** argv)
{
    // Mesh: vertices X[i] and local-to-global numbering g[k][p] = g(k,p)
    std::string filename = "square.msh";
    if (argc > 1)
        filename = argv[1];
    Mesh mesh = read_mesh(filename);
    std::vector<std::array<double, 2>> X = mesh.X;
    std::vector<std::array<int, 3>> g = mesh.g;
    int n = X.size();  // number of vertices
    int m = g.size();  // number of triangles

    // Quadrature points xhat^j and weights w_j
    double xhat[3][2] = {{1.0 / 6.0, 1.0 / 6.0},
                         {2.0 / 3.0, 1.0 / 6.0},
                         {1.0 / 6.0, 2.0 / 3.0}};
    double w[3] = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};

    // Step 1: Phihat[i][j] = phihat_i(xhat^j),  Ghat[i] = grad phihat_i
    double Phihat[3][3];
    for (int j = 0; j < 3; j++)
    {
        Phihat[0][j] = 1.0 - xhat[j][0] - xhat[j][1];
        Phihat[1][j] = xhat[j][0];
        Phihat[2][j] = xhat[j][1];
    }
    double Ghat[3][2] = {{-1.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}};

    // Step 2: A = 0, b = 0  (A is sparse: only nonzero entries are stored)
    hdnum::SparseMatrix<double>::builder A(n, n);
    hdnum::Vector<double> b(n, 0.0);

    // Step 3: loop over all elements
    for (int k = 0; k < m; k++)
    {
        // Step 3a: corners y^0, y^1, y^2
        std::array<double, 2> y0 = X[g[k][0]];
        std::array<double, 2> y1 = X[g[k][1]];
        std::array<double, 2> y2 = X[g[k][2]];

        // Step 3b: center c and K = K(c)
        double c0 = (y0[0] + y1[0] + y2[0]) / 3.0;
        double c1 = (y0[1] + y1[1] + y2[1]) / 3.0;
        double K_T = K(c0, c1);

        // Step 3c: B_T and b_T of the map mu_T(xhat) = B_T xhat + b_T
        double B[2][2] = {{y1[0] - y0[0], y2[0] - y0[0]},
                          {y1[1] - y0[1], y2[1] - y0[1]}};
        double bT[2] = {y0[0], y0[1]};

        // Step 3d: det B_T and B_T^{-T}
        double detB = B[0][0] * B[1][1] - B[0][1] * B[1][0];
        double BinvT[2][2] = {{ B[1][1] / detB, -B[1][0] / detB},
                              {-B[0][1] / detB,  B[0][0] / detB}};

        // Step 3e: G_i = B_T^{-T} Ghat_i
        double G[3][2];
        for (int i = 0; i < 3; i++)
        {
            G[i][0] = BinvT[0][0] * Ghat[i][0] + BinvT[0][1] * Ghat[i][1];
            G[i][1] = BinvT[1][0] * Ghat[i][0] + BinvT[1][1] * Ghat[i][1];
        }

        // Step 3f: E[i][j] = K (G_i . G_j) det B_T / 2
        double E[3][3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                E[i][j] = K_T * (G[i][0] * G[j][0] + G[i][1] * G[j][1]) * detB / 2.0;

        // Step 3g: r[i] = sum_j w_j f(mu_T(xhat^j)) Phihat[i][j] det B_T
        double r[3] = {0.0, 0.0, 0.0};
        for (int j = 0; j < 3; j++)
        {
            double x0 = B[0][0] * xhat[j][0] + B[0][1] * xhat[j][1] + bT[0];
            double x1 = B[1][0] * xhat[j][0] + B[1][1] * xhat[j][1] + bT[1];
            for (int i = 0; i < 3; i++)
                r[i] += w[j] * f(x0, x1) * Phihat[i][j] * detB;
        }

        // Step 3h: scatter into A and b
        for (int i = 0; i < 3; i++)
        {
            b[g[k][i]] += r[i];
            for (int j = 0; j < 3; j++)
                A[g[k][i]][g[k][j]] += E[i][j];
        }
    }

    // Boundary condition u = 0: replace equation i by z_i = 0
    for (int i = 0; i < n; i++)
    {
        if (mesh.boundary[i])
        {
            A[i].clear();
            A[i][i] = 1.0;
            b[i] = 0.0;
        }
    }

    // Solve A z = b with a sparse LU decomposition
    hdnum::SparseMatrix<double> A_final = A.build();
    hdnum::SparseMatrix<double> LU = hdnum::sparseLUDecomposition(A_final);
    hdnum::Vector<double> z = hdnum::sparseLUSolver(LU, b);

    // Output: values on screen, mesh and solution in solution.vtk (for ParaView)
    std::cout << n << " vertices, " << m << " triangles" << std::endl;
    std::cout << "vertex  x0  x1  u" << std::endl;
    for (int i = 0; i < n && i < 20; i++)
        std::cout << i << "  " << X[i][0] << "  " << X[i][1] << "  " << z[i] << std::endl;

    std::ofstream vtk("solution.vtk");
    vtk << "# vtk DataFile Version 3.0\nP1 solution\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    vtk << "POINTS " << n << " double\n";
    for (int i = 0; i < n; i++)
        vtk << X[i][0] << " " << X[i][1] << " 0\n";
    vtk << "CELLS " << m << " " << 4 * m << "\n";
    for (int k = 0; k < m; k++)
        vtk << "3 " << g[k][0] << " " << g[k][1] << " " << g[k][2] << "\n";
    vtk << "CELL_TYPES " << m << "\n";
    for (int k = 0; k < m; k++)
        vtk << "5\n";
    vtk << "POINT_DATA " << n << "\nSCALARS u double 1\nLOOKUP_TABLE default\n";
    for (int i = 0; i < n; i++)
        vtk << z[i] << "\n";

    return 0;
}
