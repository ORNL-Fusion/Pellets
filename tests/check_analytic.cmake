# Test example/analytic pellet simulation
execute_process(
    COMMAND "${PELLET_EXECUTABLE}"
    WORKING_DIRECTORY "${TEST_WORKING_DIRECTORY}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)

set(log "${stdout}\n${stderr}")

# Check if run completes with 0 exit status.
if(NOT result EQUAL 0)
    message(FATAL_ERROR "Analytic PELLET run failed (${result}):\n${log}")
endif()

# Check for errors/warnings in stdout/stderr.
if(log MATCHES "(^|\n)(ERROR|WARNING):")
    message(FATAL_ERROR "Analytic PELLET run emitted a diagnostic:\n${log}")
endif()

# Read total number of electrons ablated summed at each iteration.
string(REGEX MATCH
    "Total electrons:[ \t]*([0-9.]+E[+-][0-9]+)"
    total_electrons_match
    "${stdout}"
)
set(total_electrons "${CMAKE_MATCH_1}")

# Read total number of electrons calculated analytically using the initial and
# final pellet radii
string(REGEX MATCH
    "Analytic loss check:[ \t]*([0-9.]+E[+-][0-9]+)"
    analytic_loss_match
    "${stdout}"
)
set(analytic_loss "${CMAKE_MATCH_1}")

# Error if the electron count check isn't present in stdout.
if(total_electrons STREQUAL "" OR analytic_loss STREQUAL "")
    message(FATAL_ERROR "Could not find the analytic particle totals:\n${stdout}")
endif()

# Error if the electron count check doesn't match the known regression value
# to the first four sig. figs.
if(NOT total_electrons MATCHES "^2\\.544[0-9]*E\\+20$" OR
   NOT analytic_loss MATCHES "^2\\.544[0-9]*E\\+20$")
    message(FATAL_ERROR
        "Analytic particle totals changed: "
        "${total_electrons} versus ${analytic_loss}"
    )
endif()

# Error if output data file isn't generated.
set(summary_file
    "${TEST_WORKING_DIRECTORY}/sum_pellet_analytic_example.dat"
)
if(NOT EXISTS "${summary_file}")
    message(FATAL_ERROR "Expected summary file was not created: ${summary_file}")
endif()

# Check penetration depth
file(READ "${summary_file}" summary)
string(REGEX MATCH
    "Distance penetrated \\[m\\] =[ \t]*([0-9]+\\.[0-9]+)"
    penetration_match
    "${summary}"
)
set(penetration "${CMAKE_MATCH_1}")

# Error if the penetration depths doesn't match the known regression value 
# to the first four sig. figs.
if(NOT penetration MATCHES "^0\\.123[0-9]*$")
    message(FATAL_ERROR
        "Analytic penetration distance changed: ${penetration}"
    )
endif()
