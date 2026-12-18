set(analytic_input
    "${PROJECT_SOURCE_DIR}/examples/analytic/nml_pellet.dat"
)

set(analytic_run_dir "${CMAKE_CURRENT_BINARY_DIR}/analytic")
file(MAKE_DIRECTORY "${analytic_run_dir}")
configure_file(
    "${analytic_input}"
    "${analytic_run_dir}/nml_pellet.dat"
    COPYONLY
)

add_test(
    NAME analytic_regression
    COMMAND "${CMAKE_COMMAND}"
        "-DPELLET_EXECUTABLE=$<TARGET_FILE:xpellet>"
        "-DTEST_WORKING_DIRECTORY=${analytic_run_dir}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_analytic.cmake"
)
set_tests_properties(analytic_regression PROPERTIES
    LABELS "analytic;regression"
    TIMEOUT 30
)

set(invalid_drift_run_dir "${CMAKE_CURRENT_BINARY_DIR}/invalid_drift")
file(MAKE_DIRECTORY "${invalid_drift_run_dir}")
file(READ "${analytic_input}" invalid_drift_input)
string(REGEX REPLACE
    "k_drift[ \t]*=[ \t]*0"
    "k_drift  = 1"
    invalid_drift_input
    "${invalid_drift_input}"
)
file(WRITE
    "${invalid_drift_run_dir}/nml_pellet.dat"
    "${invalid_drift_input}"
)

add_test(
    NAME invalid_drift_rejected
    COMMAND "${CMAKE_COMMAND}"
        "-DPELLET_EXECUTABLE=$<TARGET_FILE:xpellet>"
        "-DTEST_WORKING_DIRECTORY=${invalid_drift_run_dir}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_invalid_drift.cmake"
)
set_tests_properties(invalid_drift_rejected PROPERTIES
    LABELS "input-validation"
    TIMEOUT 10
)
