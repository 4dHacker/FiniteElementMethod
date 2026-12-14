# fem2d

2D finite element method (P1 triangles) using [HDNUM](https://parcomp-git.iwr.uni-heidelberg.de/Teaching/hdnum), Gmsh and ParaView.

Pipeline: `Gmsh .geo → .msh → Mesh{points, triangles} → assemble sparse matrix (HDNUM) → solve → .vtk → ParaView`

The driver assembles and solves the Poisson problem with P1 triangles and
homogeneous Dirichlet boundary conditions. The right-hand side is selected in
`src/main.cc`; see the example problems for matching functions and meshes.

## Documentation

A step-by-step explanation of the method and the code, from the weak form to
`src/main.cc`: [German](docs/documentation_de.md) ([PDF](docs/documentation_de.pdf)),
[English](docs/documentation_en.md) ([PDF](docs/documentation_en.pdf)).

## Setup

```bash
git clone --recursive <repo-url>      # or: git submodule update --init --recursive
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

For VS Code C/C++ IntelliSense, configure the project in `build/` first. The
included configuration reads CMake's `build/compile_commands.json` for the
compiler, include paths, and language flags. Files not in the compilation
database use `/usr/bin/c++` for standard headers; adjust `compilerPath` in
`.vscode/c_cpp_properties.json` if your compiler is elsewhere.
The default VS Code build task builds the configured CMake project in `build/`.

## Run

```bash
gmsh -2 meshes/square.geo -o meshes/square.msh
./build/fem2d meshes/square.msh results/solution.vtk
paraview results/solution.vtk
```

To solve all existing meshes and write both solution and absolute-error
VTK files, run `./build/fem2d --all`. To run just one named example, use
`./build/fem2d --example disk` (available names: `square`, `square_mixed`,
`disk`, `l_shape`, and `l_shape_highres`). In VS Code, select **Run one mesh
example** and press **Ctrl+F5**, then choose the mesh when prompted. The launch
configuration builds the project first. To run every example in VS Code, select
**Run all mesh examples**; alternatively, use **Tasks: Run Task** and select
**CMake: build and run all meshes** to see the generated file paths in the
integrated terminal.
Solutions are written to `results/`, nodal exact solutions to `results/exact_values/`, and nodal absolute errors to
`results/error_values/`.

The mesh reader accepts ASCII Gmsh MSH 2.x and 4.x files.
See [example problems](docs/example-problems.md) for meshes and matching
right-hand-side lambdas.

## Layout

| Path | Purpose |
|---|---|
| `include/fem/mesh.hh` | `Mesh`: `points` (N×2), `triangles` (M×3, 0-based), `on_boundary` |
| `include/fem/mesh_reader.hh` | Gmsh MSH 2.x/4.x → `Mesh` |
| `include/fem/vtk_writer.hh` | solution → legacy VTK |
| `src/main.cc` | driver, FEM assembly, boundary conditions and solve |
| `tests/` | small checks with known answers |
| `meshes/` | `.geo` sources (commit) and small `.msh` files |
| `docs/` | documentation (German/English, Markdown and PDF), pipeline overview, example problems |
| `external/hdnum` | HDNUM git submodule |

## Team conventions

- Work on feature branches, merge via pull requests; keep `main` building.
- Commit `.geo` files, not large generated meshes or results.
- Agree on interface changes (`Mesh`, `assemble_*` signatures) before changing them.
