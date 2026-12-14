#pragma once
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "fem/mesh.hh"

// This header takes a Mesh defined in mesh.hh and fills it with data of a Gmsh-file .msh. It 
// 1. renumbers the points due to Gmsh using its own IDs, so that the indices for main.cc start at 0 and have no gaps
// 2. classifies boundary line elements using their physical groups

// The following code was mainly written by Copilot and extended with AI. The following documentation has been AI generated.

namespace fem {
namespace detail {

struct BoundaryLine {
  std::array<std::size_t, 2> nodes;
  std::vector<int> physical_tags;
  int entity_tag = 0;
};

inline void read_physical_names(std::istream& in, std::map<int, std::string>& names) {
  std::size_t count;
  if (!(in >> count)) throw std::runtime_error("Malformed Gmsh physical names");
  for (std::size_t i = 0; i < count; ++i) {
    int dimension, tag;
    std::string name;
    if (!(in >> dimension >> tag >> std::quoted(name)))
      throw std::runtime_error("Malformed Gmsh physical name");
    if (dimension == 1) {
      std::transform(name.begin(), name.end(), name.begin(),
                     [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
      names[tag] = name;
    }
  }
}

// In MSH 4.x, element blocks refer to geometric entities, not physical groups.
inline void read_msh4_entities(std::istream& in, std::map<int, std::vector<int>>& curves) {
  std::size_t counts[4];
  if (!(in >> counts[0] >> counts[1] >> counts[2] >> counts[3]))
    throw std::runtime_error("Malformed Gmsh entities");
  std::string row;
  std::getline(in, row);
  for (int dimension = 0; dimension < 4; ++dimension) {
    for (std::size_t i = 0; i < counts[dimension]; ++i) {
      if (!std::getline(in, row)) throw std::runtime_error("Malformed Gmsh entity");
      if (dimension != 1) continue;
      std::istringstream entity(row);
      int tag;
      double coordinate;
      std::size_t physical_count;
      if (!(entity >> tag)) throw std::runtime_error("Malformed Gmsh curve entity");
      for (int j = 0; j < 6; ++j)
        if (!(entity >> coordinate)) throw std::runtime_error("Malformed Gmsh curve entity");
      if (!(entity >> physical_count)) throw std::runtime_error("Malformed Gmsh curve entity");
      auto& tags = curves[tag];
      for (std::size_t j = 0; j < physical_count; ++j) {
        int physical_tag;
        if (!(entity >> physical_tag)) throw std::runtime_error("Malformed Gmsh curve entity");
        tags.push_back(physical_tag);
      }
    }
  }
}

// Helper functions, only used inside read_gmsh_msh below.
// Gmsh has two common file formats (2.x and 4.x) that store nodes and elements differently,
// so there is one reader for each section and each format.

// Reads the $Nodes section of a 2.x file. Each line is: ID x y z
inline void read_msh2_nodes(std::istream& in, Mesh& mesh,
                           std::map<std::size_t, std::size_t>& id_to_index) {
  std::size_t n;
  in >> n;  // number of nodes
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t id;
    double x, y, z;
    in >> id >> x >> y >> z;
    id_to_index[id] = mesh.points.size();  // Gmsh-ID -> our index (the next free one)
    mesh.points.push_back({x, y});         // z is always 0 in 2D and is dropped
  }
}

// Reads the $Nodes section of a 4.x file. Nodes come in blocks:
// first all IDs of a block, then all coordinates of that block.
inline void read_msh4_nodes(std::istream& in, Mesh& mesh,
                            std::map<std::size_t, std::size_t>& id_to_index) {
  std::size_t num_blocks, num_nodes, min_tag, max_tag;
  in >> num_blocks >> num_nodes >> min_tag >> max_tag;
  for (std::size_t block = 0; block < num_blocks; ++block) {
    int entity_dim, entity_tag, parametric;
    std::size_t block_size;
    in >> entity_dim >> entity_tag >> parametric >> block_size;

    // 1. read the IDs of this block
    std::vector<std::size_t> node_tags(block_size);
    for (auto& tag : node_tags) in >> tag;

    // 2. read the coordinates of this block in the same order
    for (const auto tag : node_tags) {
      double x, y, z;
      in >> x >> y >> z;
      id_to_index[tag] = mesh.points.size();  // Gmsh-ID -> our index
      mesh.points.push_back({x, y});
      // some files store extra parametric coordinates, we skip them
      if (parametric) {
        double parameter;
        for (int i = 0; i < entity_dim; ++i) in >> parameter;
      }
    }
  }
}

// Reads the $Elements section of a 2.x file.
// Type 2 = triangle (goes into mesh.triangles), type 1 = line (marks the boundary), everything else is skipped.
inline void read_msh2_elements(std::istream& in, Mesh& mesh,
                               const std::map<std::size_t, std::size_t>& id_to_index,
                               std::vector<BoundaryLine>& lines) {
  std::size_t n;
  in >> n;  // number of elements
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t id, type, num_tags;
    if (!(in >> id >> type >> num_tags))
      throw std::runtime_error("Malformed Gmsh 2.x element");
    std::vector<int> tags(num_tags);
    for (auto& tag : tags)
      if (!(in >> tag)) throw std::runtime_error("Malformed Gmsh 2.x element tags");
    if (type == 2) {
      std::size_t a, b, c;
      if (!(in >> a >> b >> c)) throw std::runtime_error("Malformed Gmsh 2.x triangle");
      // translate the three Gmsh-IDs into our indices
      mesh.triangles.push_back(
          {id_to_index.at(a), id_to_index.at(b), id_to_index.at(c)});
    } else if (type == 1) {
      std::size_t a, b;
      if (!(in >> a >> b)) throw std::runtime_error("Malformed Gmsh 2.x line");
      std::vector<int> physical_tags;
      if (!tags.empty() && tags[0] != 0) physical_tags.push_back(tags[0]);
      lines.push_back({{id_to_index.at(a), id_to_index.at(b)}, physical_tags, 0});
    } else {
      std::string rest;
      std::getline(in, rest);  // skip the rest of the line
    }
  }
}

// Reads the $Elements section of a 4.x file. Elements come in blocks,
// all elements of one block have the same type.
inline void read_msh4_elements(std::istream& in, Mesh& mesh,
                               const std::map<std::size_t, std::size_t>& id_to_index,
                               std::vector<BoundaryLine>& lines) {
  std::size_t num_blocks, num_elements, min_tag, max_tag;
  in >> num_blocks >> num_elements >> min_tag >> max_tag;
  std::string row;
  std::getline(in, row);

  for (std::size_t block = 0; block < num_blocks; ++block) {
    int entity_dim, entity_tag, element_type;
    std::size_t block_size;
    in >> entity_dim >> entity_tag >> element_type >> block_size;
    std::getline(in, row);

    // read the block line by line
    for (std::size_t i = 0; i < block_size; ++i) {
      if (!std::getline(in, row))
        throw std::runtime_error("Malformed Gmsh 4.x element section");
      std::istringstream element(row);
      std::size_t id;
      element >> id;
      if (element_type == 2) {  // triangle
        std::size_t a, b, c;
        if (!(element >> a >> b >> c))
          throw std::runtime_error("Malformed Gmsh 4.x triangle element");
        mesh.triangles.push_back(
            {id_to_index.at(a), id_to_index.at(b), id_to_index.at(c)});
      } else if (element_type == 1) {  // line on the boundary
        std::size_t a, b;
        if (!(element >> a >> b))
          throw std::runtime_error("Malformed Gmsh 4.x line element");
        if (entity_dim != 1)
          throw std::runtime_error("Gmsh line element is not on a curve entity");
        lines.push_back({{id_to_index.at(a), id_to_index.at(b)}, {}, entity_tag});
      }
    }
  }
}

}  // namespace detail

// Main function of this header, called in main.cc.
// Goes through the file, finds the sections $MeshFormat, $Nodes and $Elements
// and hands them to the matching helper function above.
inline Mesh read_gmsh_msh(const std::string& filename) {
  std::ifstream in(filename);
  if (!in) throw std::runtime_error("Cannot open mesh file: " + filename);

  Mesh mesh;
  std::map<std::size_t, std::size_t> id_to_index;  // Gmsh-ID -> our 0-based index
  std::vector<detail::BoundaryLine> lines;
  std::map<int, std::string> physical_names;
  std::map<int, std::vector<int>> curve_physical_tags;
  std::string tok;
  double version = 0.0;

  while (in >> tok) {
    if (tok == "$MeshFormat") {
      // only ASCII files of version 2.x or 4.x are supported
      int file_type;
      int data_size;
      in >> version >> file_type >> data_size;
      const bool supported_version =
          (version >= 2.0 && version < 3.0) || (version >= 4.0 && version < 5.0);
      if (!supported_version || file_type != 0)
        throw std::runtime_error("Need ASCII Gmsh msh format 2.x or 4.x");
    } else if (tok == "$PhysicalNames") {
      detail::read_physical_names(in, physical_names);
    } else if (tok == "$Entities" && version >= 4.0) {
      detail::read_msh4_entities(in, curve_physical_tags);
    } else if (tok == "$Nodes") {
      if (version < 4.0)
        detail::read_msh2_nodes(in, mesh, id_to_index);
      else
        detail::read_msh4_nodes(in, mesh, id_to_index);
    } else if (tok == "$Elements") {
      if (version < 4.0)
        detail::read_msh2_elements(in, mesh, id_to_index, lines);
      else
        detail::read_msh4_elements(in, mesh, id_to_index, lines);
    }
  }

  bool has_typed_boundaries = false;
  for (const auto& [tag, name] : physical_names)
    if (name == "dirichlet" || name == "neumann") has_typed_boundaries = true;

  mesh.on_boundary.assign(mesh.points.size(), false);
  mesh.on_boundary_neumann.assign(mesh.points.size(), false);
  mesh.on_boundary_dirichlet.assign(mesh.points.size(), false);
  for (const auto& line : lines) {
    auto tags = line.physical_tags;
    if (version >= 4.0) {
      const auto entity = curve_physical_tags.find(line.entity_tag);
      if (entity != curve_physical_tags.end()) tags = entity->second;
    }
    bool dirichlet = false;
    bool neumann = false;
    for (const auto tag : tags) {
      const auto name = physical_names.find(tag);
      if (name == physical_names.end()) continue;
      dirichlet |= name->second == "dirichlet";
      neumann |= name->second == "neumann";
    }
    if (dirichlet && neumann)
      throw std::runtime_error("Boundary edge belongs to both Dirichlet and Neumann groups");
    if (!dirichlet && !neumann) {
      if (has_typed_boundaries)
        throw std::runtime_error("Boundary edge has no Dirichlet or Neumann physical group");
      dirichlet = true;
    }
    auto& flags = dirichlet ? mesh.on_boundary_dirichlet : mesh.on_boundary_neumann;
    auto& edges = dirichlet ? mesh.dirichlet_edges : mesh.neumann_edges;
    edges.push_back(line.nodes);
    for (const auto node : line.nodes) {
      mesh.on_boundary[node] = true;
      flags[node] = true;
    }
  }
  return mesh;
}

// Leftover from the time when only format 2.x was supported, not used in main.cc
inline Mesh read_gmsh_msh2(const std::string& filename) {
  return read_gmsh_msh(filename);
}

}  // namespace fem
