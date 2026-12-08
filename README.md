# A minimal finite element solver in C++

This program solves the Poisson problem

    -div( K(x) grad u(x) ) = f(x)   in Omega,      u = 0 on the boundary

with linear (P1) finite elements on a triangle mesh. It is written for
teaching: the code is short, linear (one `main` function, top to bottom) and
follows the handout *Minimal Finite Element Formulation* (P. Bastian)
step by step. It is not meant to be fast.

## Files

| File             | What it contains                                                    |
|------------------|---------------------------------------------------------------------|
| `fem.cc`         | The finite element method: read mesh, assemble, solve, write output |
| `gmsh_reader.hh` | Reads a Gmsh `.msh` file (can be used as a black box)               |
| `square.msh`     | Tiny hand-written mesh: unit square, 5 vertices, 4 triangles        |
| `disk.msh`       | Unit disk made with Gmsh (from `disk.geo`), 123 vertices            |
| `external/hdnum` | HDNUM library (sparse matrix and sparse LU solver), git submodule   |

## Build and run

HDNUM is included as a git submodule, so clone with `--recursive`
(or run `git submodule update --init` in an existing clone).
You need a C++ compiler (for example g++). In this folder:

```
g++ -std=c++17 -O2 -I external/hdnum fem.cc -o fem
./fem square.msh
./fem disk.msh
```

The program prints the solution value at each vertex and writes
`solution.vtk`. Open that file in [ParaView](https://www.paraview.org) and
color by `u` to see the solution.

To solve a different problem, change the functions `K` and `f` at the top of
`fem.cc`. To use another mesh, create it with Gmsh, e.g.
`gmsh -2 disk.geo -o disk.msh`.

## How the code follows the handout

The comments in `fem.cc` carry the step numbers of the handout:

| Handout                                | `fem.cc`                                    |
|----------------------------------------|-------------------------------------------------|
| Mesh: vertices `x^i`, numbering `g(k,p)` | `X[i]`, `g[k][p]` (from `read_mesh`)          |
| Quadrature points / weights            | `xhat[j]`, `w[j]`                               |
| Step 1: `Phihat_ij`, `Ghat_i`          | `Phihat[i][j]`, `Ghat[i]`                       |
| Step 2: `A = 0`, `b = 0`               | sparse matrix builder `A`, vector `b`           |
| Step 3a-h: element loop                | `for (int k = 0; k < m; k++)` with comments 3a-3h |
| Solve linear system                    | boundary rows, then sparse LU from HDNUM        |

Two small notes when reading the handout next to the code:

* Step 3e: the gradients must be transformed with the **transposed** inverse,
  `G_i = B_T^{-T} Ghat_i` (the one computed in step 3d).
* Step 3g: the weight belongs to the quadrature point, so it is `w_j`.

The handout ends with "Solve linear system". Before solving we build in the
boundary condition `u = 0`: for every boundary vertex `i`, equation `i` is
replaced by `z_i = 0`.

## Notes on the code

* **Sparse matrix.** `A` is an HDNUM *builder*: `A[i][j] += value` adds to an
  entry, and only entries that were touched are stored. After assembly,
  `A.build()` turns it into the final matrix for the solver.
* **Step 3d.** For a 2x2 matrix `(a b; c d)` the inverse is
  `(d -b; -c a) / det`; `BinvT` is its transpose. `det B_T` is twice the
  triangle area and is positive because the mesh reader orders the corners
  counter-clockwise.
* **Step 3f.** The gradients are constant on a triangle, so the integral is
  the integrand times the area `det B_T / 2`.
* **Step 3g.** The quadrature point `xhat^j` is mapped to the triangle with
  `x = B_T xhat^j + b_T` before `f` is evaluated.
* **Output.** `solution.vtk` is the simple legacy VTK text format: the
  vertices, the triangles (cell type 5) and one value `u` per vertex.

## Checking the result

**By hand (`square.msh`).** The only interior vertex is the center (0.5, 0.5).
Each of the 4 triangles has area 1/4, the gradient of the center basis
function has length 2 on each triangle, so each triangle adds
`1/4 * 4 = 1` to the diagonal entry and `1/4 * 1/3 = 1/12` to the right hand
side. Together: `4 z = 4/12`, so `z = 1/12 = 0.0833333`, which is what the
program prints.

**Against the exact solution (`disk.msh`).** On the unit disk with `K = f = 1`
the exact solution is `u = (1 - x0^2 - x1^2) / 4`, with maximum 0.25 at the
center. The program gives a maximum of 0.248 and the largest error at a
vertex is about 0.001.
