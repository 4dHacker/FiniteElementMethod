# test_assembly.cc tests functions from the first project structure that no longer exist,
# the assembly now lives directly in src/main.cc. Therefore this test is disabled:
# add_executable(test_assembly test_assembly.cc)
# target_link_libraries(test_assembly PRIVATE fem)
# add_test(NAME assembly COMMAND test_assembly)

add_executable(test_mesh_reader test_mesh_reader.cc)
target_link_libraries(test_mesh_reader PRIVATE fem)
add_test(
  NAME mesh_reader
  COMMAND test_mesh_reader
    ${CMAKE_SOURCE_DIR}/meshes/square.msh
    ${CMAKE_CURRENT_SOURCE_DIR}/data/minimal_v4.msh
    ${CMAKE_SOURCE_DIR}/meshes/square_mixed.msh
    ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed_v4.msh
    ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed_unclassified_v2.msh
    ${CMAKE_SOURCE_DIR}/meshes/disk.msh
    ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed_conflicting_v4.msh
)

add_executable(test_results test_results.cc ../src/simulation.cc)
target_link_libraries(test_results PRIVATE fem)
add_test(
  NAME l_shape_results
  COMMAND test_results
    ${CMAKE_SOURCE_DIR}/meshes/l_shape.msh
    ${CMAKE_CURRENT_BINARY_DIR}/l_shape_error.vtk
)

add_executable(test_mixed_results test_mixed_results.cc ../src/simulation.cc)
target_link_libraries(test_mixed_results PRIVATE fem)
add_test(
  NAME mixed_results
  COMMAND test_mixed_results ${CMAKE_SOURCE_DIR}/meshes/square_mixed.msh
)
