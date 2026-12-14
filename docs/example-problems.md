Erstellt mit KI
# Example problems

The program solves `-Δu = f` with zero Dirichlet values on the mesh boundary.
For each example below, replace the `f` lambda in `src/main.cc`, rebuild, and
run the matching mesh. The listed exact solution is useful for checking the
shape and sign of the computed result in ParaView.

Generate the disk and L-shaped meshes with Gmsh (the default output is MSH 4.x,
which the reader supports):

```bash
gmsh -2 meshes/disk.geo -o meshes/disk.msh
gmsh -2 meshes/l_shape.geo -o meshes/l_shape.msh
```

## Unit square

Mesh: `meshes/square.msh` (generated from `meshes/square.geo`).

Exact solution: `u(x,y) = sin(πx) sin(πy)`.

```cpp
const double pi = std::acos(-1.0);
auto f = [pi](double x, double y) {
  return 2.0 * pi * pi * std::sin(pi * x) * std::sin(pi * y);
};
```

## Unit disk

Mesh: `meshes/disk.msh`.

Exact solution: `u(x,y) = 1 - x² - y²`.

```cpp
auto f = [](double, double) { return 4.0; };
```

## L-shaped domain

Mesh: `meshes/l_shape.msh`. The domain is `[0,1]²` with
`[0,0.5] × [0.5,1]` removed.

Define `p(t) = t(1-t)(t-0.5)` and use the exact solution
`u(x,y) = p(x)p(y)`. This vanishes on every boundary segment.

```cpp
const auto p = [](double t) { return t * (1.0 - t) * (t - 0.5); };
const auto p_second = [](double t) { return 3.0 - 6.0 * t; };
auto f = [p, p_second](double x, double y) {
  return -(p_second(x) * p(y) + p(x) * p_second(y));
};
```

Run any case and view its solution with ParaView:

```bash
cmake --build build --target fem2d
./build/fem2d meshes/disk.msh results/disk.vtk
paraview results/disk.vtk
```

## Mixed Dirichlet and Neumann boundaries

The unit-square mesh `meshes/square_mixed.msh` is generated from
`meshes/square_mixed.geo`:

```bash
gmsh -2 -format msh2 meshes/square_mixed.geo -o meshes/square_mixed.msh
```

The mesh labels boundary **edges** with Gmsh physical curves: `Dirichlet`
(physical tag 1) on the left side, and `Neumann` (physical tag 2) on the
other three sides. The triangles belong to the `domain` physical surface
(tag 3). In MSH 2.2, the first tag of each element is its physical tag.

Run either mixed problem with:

```bash
./build/fem2d --example square_mixed
./build/fem2d --example square_mixed_zero_flux
```

The `square_mixed` example uses Ω = (0,1)² and K = 1:

- `-Δu = 0` in Ω.
- `u = 0` on the left edge, x = 0.
- `∇u · n = 1` on the right edge, x = 1.
- `∇u · n = 0` on the top and bottom edges.

Here `n` is the outward unit normal. The exact solution is `u(x,y) = x`,
which is representable exactly by P1 elements.

The `square_mixed_zero_flux` example uses the same boundary partition, but
prescribes zero flux on all Neumann edges. Its exact solution is
`u(x,y) = sin(πx/2)`, with source `f(x,y) = (π²/4) sin(πx/2)`. It vanishes
on x = 0, has zero normal derivative on x = 1, and is independent of y, so
the normal derivative is also zero on the top and bottom edges.

For both examples, the weak form has `+∫Γ_N h v ds` on the right-hand side,
where `h = ∇u · n` for K = 1. Vertices shared by Dirichlet and Neumann edges
are constrained by the Dirichlet condition; boundary type is assigned to
edges, not exclusively to vertices.

The mesh reader recognizes `Dirichlet` and `Neumann` physical curve names
(case-insensitive) in MSH 2.x and 4.x files. It stores both the edges and
vertex flags for each type; a shared corner belongs to both. For legacy meshes
without either name, all line elements are treated as Dirichlet. If either
name is present, every line element must have exactly one of these types;
unclassified or conflicting edges are rejected.

The solver applies Dirichlet conditions only at Dirichlet vertices and
assembles the Neumann edge integral. Zero-flux edges need no special boundary
load because their Neumann contribution is zero.
