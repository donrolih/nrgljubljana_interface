# Copy the references and their tolerances (X.ref.json, see ref_compare.py) to binary dir
file(GLOB_RECURSE all_h5_ref_files RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.ref.h5 *.ref.json)
foreach(file ${all_h5_ref_files})
  configure_file(${file} ${file} COPYONLY)
endforeach()

# List of all tests, by CTest label: unit (no NRG run), solver (short NRG runs), long (manual)
set(unit_tests 9_hilbert_transform 12_dmft_functions 27_struktura_lattice)
set(solver_tests 1_SIAM_QS 2_SIAM_QSZ 3_2orb-UJ_QS 4_mesh_max=10 5_bandrescale 6_solver_h5io
  7_solve_twice 8_solve_last 10_options_and_result 11_deferred_broadening 13_dmft_loop 14_dmft_hubbard_short 15_library_route 16_separate_calls
  17_SIAM_ISO 18_Holstein 19_block_structure 20_dmft_nambu 21_orbital_mixing 22_siam_field 23_2orb_uj_u1 24_perl_routes 25_matrix_blocks 26_spectral_hermiticity
  28_struktura_loop)
set(long_tests)
set(all_tests ${unit_tests} ${solver_tests} ${long_tests})

foreach(test ${all_tests})
  get_filename_component(test_name ${test} NAME_WE)
  get_filename_component(test_dir ${test} DIRECTORY)
  add_test(NAME Py_${test_name} COMMAND ${TRIQS_PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/${test_dir}/${test_name}.py WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test_dir})
  set_property(TEST Py_${test_name} APPEND PROPERTY ENVIRONMENT_MODIFICATION
    "PYTHONPATH=path_list_prepend:${PROJECT_BINARY_DIR}/python"
    "PATH=path_list_prepend:${nrgljubljana_BINARY_DIR}/tools")
  set_property(TEST Py_${test_name} APPEND PROPERTY ENVIRONMENT
    NRGIF_MODEL_DIR=${PROJECT_SOURCE_DIR}/models
    ${SANITIZER_RT_PRELOAD}
  )
endforeach()

# The struktura lattice needs struktura (optional): its installation prefix, from STRUKTURA_ROOT (the struktura
# module sets it) or -DSTRUKTURA_ROOT=...; without it the test is skipped
set(STRUKTURA_ROOT "$ENV{STRUKTURA_ROOT}" CACHE PATH "Installation prefix of struktura, for the test of the struktura lattice")
foreach(test Py_27_struktura_lattice Py_28_struktura_loop)
  if(STRUKTURA_ROOT)
    set_property(TEST ${test} APPEND PROPERTY ENVIRONMENT_MODIFICATION "PYTHONPATH=path_list_append:${STRUKTURA_ROOT}")
  endif()
  set_property(TEST ${test} PROPERTY SKIP_RETURN_CODE 77)
endforeach()

foreach(label unit solver long)
  foreach(test ${${label}_tests})
    get_filename_component(test_name ${test} NAME_WE)
    set_property(TEST Py_${test_name} APPEND PROPERTY LABELS ${label})
  endforeach()
endforeach()

# MPI testing (short NRG runs: label solver)
macro(add_mpi_test TestName NumProc)
  get_filename_component(test_name ${TestName} NAME_WE)
  get_filename_component(test_dir ${TestName} DIRECTORY)
  add_test(NAME ${TestName}_np${NumProc}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${NumProc} ${MPIEXEC_PREFLAGS} ${TRIQS_PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/${test_dir}/${test_name}.py 
           ${MPIEXEC_POSTFLAGS} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test_dir})
  set_property(TEST ${TestName}_np${NumProc} APPEND PROPERTY ENVIRONMENT_MODIFICATION
    "PYTHONPATH=path_list_prepend:${CMAKE_BINARY_DIR}/python"
    "PATH=path_list_prepend:${nrgljubljana_BINARY_DIR}/tools")
  set_property(TEST ${TestName}_np${NumProc} APPEND PROPERTY ENVIRONMENT
    NRGIF_MODEL_DIR=${PROJECT_SOURCE_DIR}/models
    ${SANITIZER_RT_PRELOAD}
  )
  set_property(TEST ${TestName}_np${NumProc} APPEND PROPERTY LABELS solver)
endmacro()

add_mpi_test(MPI_SIAM_QS 1)
add_mpi_test(MPI_SIAM_QS 2)
add_mpi_test(MPI_SIAM_QS 3)
add_mpi_test(MPI_SIAM_QS 4)
add_mpi_test(MPI_independent_solvers 2)
add_mpi_test(14_dmft_hubbard_short 2)
add_mpi_test(15_library_route 2)
add_mpi_test(16_separate_calls 2)
add_mpi_test(28_struktura_loop 2)
if(STRUKTURA_ROOT)
  set_property(TEST 28_struktura_loop_np2 APPEND PROPERTY ENVIRONMENT_MODIFICATION "PYTHONPATH=path_list_append:${STRUKTURA_ROOT}")
endif()
set_property(TEST 28_struktura_loop_np2 PROPERTY SKIP_RETURN_CODE 77)
