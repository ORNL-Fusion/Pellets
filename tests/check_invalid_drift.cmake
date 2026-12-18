# Test error/exit for unsupported k_drift = 1 flag.
execute_process(
    COMMAND "${PELLET_EXECUTABLE}"
    WORKING_DIRECTORY "${TEST_WORKING_DIRECTORY}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)

set(log "${stdout}\n${stderr}")

# Error if k_drift = 1 runs with 0 exit code.
if(result EQUAL 0)
    message(FATAL_ERROR "k_drift=1 was accepted unexpectedly:\n${log}")
endif()

# Error if the run fails but doesn't produce the intended error message.
if(NOT log MATCHES "ERROR: k_drift=1:")
    message(FATAL_ERROR
        "k_drift=1 failed without the expected validation message:\n${log}"
    )
endif()
