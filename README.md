# A minimal finite element solver in C++

This program solves the Poisson problem

    -div( K(x) grad u(x) ) = f(x)   in Omega,      u = g on the boundary

with linear (P1) finite elements on a triangle mesh. It is written for
teaching: the code is short, linear (one `main` function, top to bottom) and
follows the handout *Minimal Finite Element Formulation* (P. Bastian)
step by step. It is not meant to be fast.

## Files

| File              | What it contains                                                    |
|-------------------|---------------------------------------------------------------------|
| `fem.cc`          | The finite element method: read mesh, assemble, solve, write output |
| `gmsh_reader.hh`  | Reads a Gmsh `.msh` file (can be used as a black box)               |
| `square.msh`      | Tiny hand-written mesh: unit square, 5 vertices, 4 triangles        |
| `square_fine.msh` | Unit square made with Gmsh, 142 vertices                            |
| `disk.msh`        | Unit disk made with Gmsh (from `disk.geo`), 123 vertices            |
| `external/hdnum`  | HDNUM library (vectors, matrices, sparse LU solver), git submodule  |

## Build and run

HDNUM is included as a git submodule, so clone with `--recursive`
(or run `git submodule update --init` in an existing clone).
You need a C++20 compiler (for example g++ 10 or newer). In this folder:

```
g++ -std=c++20 -O2 -I external/hdnum fem.cc -o fem
./fem square_fine.msh
./fem disk.msh
```

The program prints the largest error at the vertices and writes
`solution.vtk`. Open that file in [ParaView](https://www.paraview.org) and
color by `u` to see the solution.

To solve a different problem, change the functions `K`, `f`, `u_exact` and
`g` at the top of `fem.cc`. Each of them takes a point `x` and uses `x[0]`
and `x[1]`. The example is `u = 1 - x0^2 - x1^2`, so `f = 4`, and the exact
solution is also used as boundary value `g`.

## How the code follows the handout

| Handout                                  | `fem.cc`                                          |
|------------------------------------------|---------------------------------------------------|
| Mesh: vertices `x^i`, numbering `g(k,p)` | `mesh.X[i]`, `mesh.g[k][p]` (from `read_mesh`)    |
| Quadrature points / weights              | `xhat[q]` (hdnum vectors), `w[q]`                 |
| Step 1: `Phihat_ij`, `Ghat_i`            | `Phihat[i][q]`, `Ghat[i]`                         |
| Step 2: `A = 0`, `b = 0`                 | sparsity pattern of `A` from the mesh, `b = 0`    |
| Step 3a-h: element loop                  | `for (int k = 0; k < m; k++)` with comments 3a-3h |
| Solve linear system                      | boundary rows `z_i = g(x^i)`, sparse LU from HDNUM |

Differences from the handout, and why:

* **Steps 3b, 3f, 3g.** The handout evaluates `K` once at the center of the
  triangle. We evaluate `K` and `f` at the quadrature points instead, in one
  loop over the quadrature points (the outermost loop), so `K` may vary
  inside a triangle: `E_ij = sum_q w_q K(x^q) (G_i . G_j) det B_T`.
  For constant `K` this is exactly `K (G_i . G_j) det B_T / 2`.
* **Step 3e.** The gradients are transformed with the **transposed**
  inverse, `G_i = B_T^{-T} Ghat_i` (the handout writes `B_T^{-1}`).
* **Step 3g.** The weight belongs to the quadrature point, so it is `w_j`.
* **Boundary values.** The handout has `u = 0`. We allow any `g`: for every
  boundary vertex `i`, equation `i` is replaced by `z_i = g(x^i)`.

## Notes on the code

* **HDNUM types.** Points and small vectors (vertices `X[i]`, quadrature
  points `xhat[q]`, gradients `G_i`, `r`) are `hdnum::Vector`, small matrices
  (`B`, `E`) are `hdnum::DenseMatrix`. The code uses the HDNUM operators:
  `BinvT * Ghat[i]` is a matrix-vector product, `B * xhat[q] + bT` maps a
  quadrature point to the triangle, and `G[i] * G[j]` is the scalar product.
* **Problem functions.** `K`, `f`, `u_exact` and `g` take the point as one
  argument of type `auto` (C++20), so any type with `x[0]`, `x[1]` works.
* **Sparse matrix.** `a_ij` can only be nonzero if vertices `i` and `j`
  belong to a common triangle. Step 2 first registers these positions
  (`addEntry`) and builds the matrix; step 3h then adds to them with
  `A.get(i, j) += ...`. For the boundary condition we go through the rows of
  `A` and only touch the stored (nonzero) entries.
* **Step 3d.** For a 2x2 matrix `(a b; c d)` the inverse is
  `(d -b; -c a) / det`; `BinvT` is its transpose. `det B_T` is twice the
  triangle area and is positive because the mesh reader orders the corners
  counter-clockwise.
* **Output.** `solution.vtk` is the simple legacy VTK text format: the
  vertices, the triangles (cell type 5) and one value `u` per vertex.

## Checking the result

**By hand (`square.msh`).** The only interior vertex is the center c.
On the bottom triangle (0,0), (1,0), (0.5,0.5) the basis functions are
`1 - x0 - x1`, `x0 - x1` and `2 x1`, with gradients (-1,-1), (1,-1), (0,2).
The triangle has area 1/4, so it adds `1/4 * 4 = 1` to `a_cc` and
`1/4 * (-2) = -1/2` to the entry of each of its two corners. Together the
four triangles give `4 z_c - (z_1 + z_2 + z_3 + z_4) = b_c` with
`b_c = 4 * (4 * 1/4 * 1/3) = 4/3`. The corner values are
`g = 1, 0, -1, 0`, which sum to 0, so `z_c = 1/3`. The exact value is 1/2,
so the program reports the error 1/6 = 0.166667 on this very coarse mesh.

**Finer meshes.** The error becomes small when the mesh is refined:
about 0.001 on `square_fine.msh` and 0.004 on `disk.msh` (whose boundary is
only approximated by straight edges). With a variable coefficient,
`K = 1 + x0` and `f = 4 + 6 x0`, the errors are about the same.
