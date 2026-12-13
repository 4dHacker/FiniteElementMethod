// gmsh_reader.hh
//
// Reads a triangle mesh written by the mesh generator Gmsh (https://gmsh.info)
// and returns exactly the data used in the handout "Minimal Finite Element
// Formulation":
//
//   X[i]        coordinates (x_0, x_1) of vertex i (an hdnum vector), 0 <= i < n
//   g[k][p]     global number of local corner p of triangle k, 0 <= k < m, 0 <= p < 3
//   boundary[i] true if vertex i lies on the boundary of the domain
//
// This file is NOT part of the finite element method itself. You can use it as
// a black box: call read_mesh("file.msh") and use the result.
//
// Supported files: ASCII .msh files in format version 2.2 or 4.1
// (4.1 is what Gmsh writes by default, 2.2 is easier to write by hand).
// The mesh must consist of straight (first order) triangles in the x-y plane.
//
// How we find the boundary: Gmsh also stores the line segments on the
// boundary of the domain (element type 1). Every vertex of such a line
// segment is a boundary vertex.

#pragma once

#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "hdnum.hh"

// The three lists that describe a mesh, bundled together.
struct Mesh
{
    std::vector<hdnum::Vector<double>> X;  // vertex coordinates, X[i] = (x_0, x_1)
    std::vector<std::array<int, 3>> g;     // three vertex numbers per triangle
    std::vector<bool> boundary;            // is vertex i on the boundary?
};

// Stop the program with an error message.
void mesh_error(std::string message)
{
    std::cerr << "Error while reading the mesh: " << message << std::endl;
    std::exit(1);
}

// Gmsh numbers vertices with "tags" that start at 1 and may have gaps.
// We number vertices 0, 1, 2, ... in the order we read them.
// tag_to_index translates a Gmsh tag into our number.
std::map<int, int> tag_to_index;

// Store one vertex read from the file.
void add_vertex(Mesh& mesh, int tag, double x, double y)
{
    tag_to_index[tag] = mesh.X.size();
    mesh.X.push_back(hdnum::Vector<double>{x, y});
    mesh.boundary.push_back(false);  // corrected later by boundary lines
}

// How many vertices does a Gmsh element of this type have?
// We only accept the types that occur in a 2D triangle mesh.
int vertices_per_element(int type)
{
    if (type == 15) return 1;  // a single point (corner of the geometry)
    if (type == 1) return 2;   // a line segment (on the boundary)
    if (type == 2) return 3;   // a triangle
    mesh_error("element type " + std::to_string(type) +
               " is not supported (only straight triangles)");
    return 0;
}

// Read the vertex tags of one element and store it.
void read_element_vertices(std::ifstream& file, Mesh& mesh, int type)
{
    int count = vertices_per_element(type);
    int tags[3];
    for (int p = 0; p < count; p++)
        file >> tags[p];

    if (type == 1)  // boundary line: mark both end points as boundary vertices
    {
        mesh.boundary[tag_to_index[tags[0]]] = true;
        mesh.boundary[tag_to_index[tags[1]]] = true;
    }
    if (type == 2)  // triangle: translate tags into our vertex numbers
    {
        mesh.g.push_back({tag_to_index[tags[0]],
                          tag_to_index[tags[1]],
                          tag_to_index[tags[2]]});
    }
}

// ---------------------------------------------------------------------------
// Format 2.2:
//   $Nodes                      $Elements
//   number_of_nodes             number_of_elements
//   tag x y z                   tag type number_of_extra_tags extra_tags... vertex_tags...
//   ...                         ...
// ---------------------------------------------------------------------------

void read_nodes_v2(std::ifstream& file, Mesh& mesh)
{
    int number_of_nodes;
    file >> number_of_nodes;
    for (int i = 0; i < number_of_nodes; i++)
    {
        int tag;
        double x, y, z;
        file >> tag >> x >> y >> z;
        add_vertex(mesh, tag, x, y);
    }
}

void read_elements_v2(std::ifstream& file, Mesh& mesh)
{
    int number_of_elements;
    file >> number_of_elements;
    for (int e = 0; e < number_of_elements; e++)
    {
        int tag, type, number_of_extra_tags, extra_tag;
        file >> tag >> type >> number_of_extra_tags;
        for (int t = 0; t < number_of_extra_tags; t++)
            file >> extra_tag;  // physical group etc., not needed here
        read_element_vertices(file, mesh, type);
    }
}

// ---------------------------------------------------------------------------
// Format 4.1: nodes and elements come in blocks (one block per geometric
// entity: point, curve or surface).
//   $Nodes
//   number_of_blocks number_of_nodes min_tag max_tag
//     entity_dimension entity_tag parametric number_of_nodes_in_block
//     tag                (one line per node in the block)
//     x y z [u v]        (one line per node in the block)
//   $Elements
//   number_of_blocks number_of_elements min_tag max_tag
//     entity_dimension entity_tag element_type number_of_elements_in_block
//     tag vertex_tags... (one line per element in the block)
// ---------------------------------------------------------------------------

void read_nodes_v41(std::ifstream& file, Mesh& mesh)
{
    int number_of_blocks, number_of_nodes, min_tag, max_tag;
    file >> number_of_blocks >> number_of_nodes >> min_tag >> max_tag;
    for (int block = 0; block < number_of_blocks; block++)
    {
        int dimension, entity, parametric, nodes_in_block;
        file >> dimension >> entity >> parametric >> nodes_in_block;

        // First all tags of the block, then all coordinates.
        std::vector<int> tags(nodes_in_block);
        for (int i = 0; i < nodes_in_block; i++)
            file >> tags[i];
        for (int i = 0; i < nodes_in_block; i++)
        {
            double x, y, z, parameter;
            file >> x >> y >> z;
            if (parametric == 1)  // extra parametric coordinates, skip them
                for (int d = 0; d < dimension; d++)
                    file >> parameter;
            add_vertex(mesh, tags[i], x, y);
        }
    }
}

void read_elements_v41(std::ifstream& file, Mesh& mesh)
{
    int number_of_blocks, number_of_elements, min_tag, max_tag;
    file >> number_of_blocks >> number_of_elements >> min_tag >> max_tag;
    for (int block = 0; block < number_of_blocks; block++)
    {
        int dimension, entity, type, elements_in_block;
        file >> dimension >> entity >> type >> elements_in_block;
        for (int e = 0; e < elements_in_block; e++)
        {
            int tag;
            file >> tag;
            read_element_vertices(file, mesh, type);
        }
    }
}

// ---------------------------------------------------------------------------
// The function you call.
// ---------------------------------------------------------------------------

Mesh read_mesh(std::string filename)
{
    std::ifstream file(filename);
    if (!file)
        mesh_error("cannot open file " + filename);

    Mesh mesh;
    tag_to_index.clear();

    // The file consists of sections "$Name ... $EndName".
    // We read the sections we need and skip all others.
    std::string version = "";
    std::string word;
    while (file >> word)
    {
        if (word == "$MeshFormat")
        {
            int is_binary, size_of_double;
            file >> version >> is_binary >> size_of_double;
            if (is_binary != 0)
                mesh_error("binary files are not supported, save as ASCII");
            if (version != "2.2" && version != "4.1")
                mesh_error("format version " + version + " is not supported (use 2.2 or 4.1)");
        }
        else if (word == "$Nodes")
        {
            if (version == "2.2") read_nodes_v2(file, mesh);
            else read_nodes_v41(file, mesh);
        }
        else if (word == "$Elements")
        {
            if (version == "2.2") read_elements_v2(file, mesh);
            else read_elements_v41(file, mesh);
        }
        // Any other word ($EndNodes, $PhysicalNames, contents of $Entities, ...)
        // is simply skipped.
        if (file.fail())
            mesh_error("unexpected content in section " + word);
    }

    if (mesh.g.size() == 0)
        mesh_error("the file contains no triangles");

    // The handout assumes counter-clockwise corners, i.e. det(B_T) > 0.
    // If a triangle is clockwise, swapping two corners fixes this.
    for (int k = 0; k < (int)mesh.g.size(); k++)
    {
        hdnum::Vector<double> y0 = mesh.X[mesh.g[k][0]];
        hdnum::Vector<double> y1 = mesh.X[mesh.g[k][1]];
        hdnum::Vector<double> y2 = mesh.X[mesh.g[k][2]];
        double det = (y1[0] - y0[0]) * (y2[1] - y0[1]) - (y2[0] - y0[0]) * (y1[1] - y0[1]);
        if (det == 0)
            mesh_error("triangle " + std::to_string(k) + " has zero area");
        if (det < 0)
            std::swap(mesh.g[k][1], mesh.g[k][2]);
    }

    return mesh;
}
