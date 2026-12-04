MODULE PELLET_LOG_MOD
!-------------------------------------------------------------------------------
! PELLET_LOG is a module that contains routines to output different debug
!            output levels.
!
! 2026/08/24 R.L.B.
!
!-------------------------------------------------------------------------------

USE ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT, ERROR_UNIT
USE SPEC_KIND_MOD
IMPLICIT NONE

!--------------------------------------------
! Declare local variables

INTEGER, PARAMETER :: &
  LOG_ERROR   = 1,    & ! Errors that terminate the run.
  LOG_WARNING = 2,    & ! Doesn't terminate run, but could be problematic.
  LOG_INFO    = 3,    & ! General tracking of simulation progression.
  LOG_DEBUG   = 4,    & ! Output data where common issues occur.
  LOG_TRACE   = 5       ! High detail output, comprehensive.

INTEGER :: configured_level = LOG_INFO
INTEGER :: log_unit = OUTPUT_UNIT

  CONTAINS
  
  LOGICAL FUNCTION LOG_ENABLED(level)
    INTEGER, INTENT(IN) :: level
    LOG_ENABLED = level <= configured_level
  END FUNCTION LOG_ENABLED

  SUBROUTINE LOG_MSG(level, component, message)

    INTEGER, INTENT(IN) :: &
      level                  ! What level of information to output.
    CHARACTER(len=*), INTENT(IN) :: &
      component,                    & ! Name of specific module or subroutine etc.
      message                         ! Message describing the reason for the output.

    CHARACTER(len=7) :: level_name
    INTEGER :: destination

    IF(level > configured_level) RETURN

    SELECT CASE(level)
    CASE(LOG_ERROR)
      level_name = 'ERROR'
      destination = ERROR_UNIT
    CASE(LOG_WARNING)
      level_name = 'WARNING'
      destination = log_unit
    CASE(LOG_INFO)
      level_name = 'INFO'
      destination = log_unit
    CASE(LOG_DEBUG)
      level_name = 'DEBUG'
      destination = log_unit
    CASE(LOG_TRACE)
      level_name = 'TRACE'
      destination = log_unit
    CASE DEFAULT
      level_name = 'UNKNOWN'
      destination = log_unit
    END SELECT

    WRITE(destination, '(a,a,a,a,a)') &
      '[', TRIM(level_name), '][', TRIM(component), '] '//TRIM(message)

    IF(level <= LOG_WARNING) FLUSH(destination)

  END SUBROUTINE LOG_MSG

  SUBROUTINE LOG_SET_LEVEL(level)

  CHARACTER(len=*), INTENT(IN) :: level

  SELECT CASE(TRIM(ADJUSTL(level)))
  CASE('error', 'ERROR')
    configured_level = LOG_ERROR

  CASE('warning', 'WARNING', 'warn', 'WARN')
    configured_level = LOG_WARNING

  CASE('info', 'INFO')
    configured_level = LOG_INFO

  CASE('debug', 'DEBUG')
    configured_level = LOG_DEBUG

  CASE('trace', 'TRACE')
    configured_level = LOG_TRACE

  CASE DEFAULT
    WRITE(ERROR_UNIT, '(a)') &
      '[ERROR][PELLET_LOG] Invalid log_level: '//TRIM(level)
    WRITE(ERROR_UNIT, '(a)') &
      'Valid levels: error, warning, info, debug, trace'
    FLUSH(ERROR_UNIT)
    ERROR STOP 1
  END SELECT

END SUBROUTINE LOG_SET_LEVEL

SUBROUTINE LOG_SECTION(level, title)

  INTEGER, INTENT(IN) :: level
  CHARACTER(len=*), INTENT(IN), OPTIONAL :: title

  INTEGER :: destination

  IF(level > configured_level) RETURN

  destination = log_unit
  IF(level == LOG_ERROR) destination = ERROR_UNIT

  WRITE(destination, '(a)') ''

  WRITE(destination, '(a)') REPEAT('-', 72)

  IF(PRESENT(title)) THEN
    WRITE(destination, '(a)') TRIM(title)
    WRITE(destination, '(a)') REPEAT('-', 72)
  ENDIF

END SUBROUTINE LOG_SECTION

SUBROUTINE LOG_EQ(r0,a0,bt0,s0,e0,e1,d1,q0,q1)

  REAL(KIND=rspec), INTENT(IN) :: &
    r0, a0, bt0, s0, e0, e1, d1, q0, q1

  CHARACTER(len=80) :: lines(9)
  INTEGER :: ii

  IF(.NOT. LOG_ENABLED(LOG_DEBUG)) RETURN

  WRITE(lines,'(a,es14.6,8(/,a,1x,es14.6))') &
    'Major radius (r0) [m]: ', r0, &
    'Minor radius (a0) [m]: ', a0, &
    'Toroidal B field (bt0) [T]: ', bt0, &
    'Axis shift (s0) [-]: ', s0, &
    'Elongation at axis (e0) [-]: ', e0, &
    'Elongation at edge (e1) [-]: ', e1, &
    'Triangularity at edge (d1) [-]: ', d1, &
    'Safety factor at axis (q0) [-]: ', q0, &
    'Safety factor at edge (q1) [-]: ', q1

  DO ii=1,SIZE(lines)
    CALL LOG_MSG(LOG_DEBUG, 'PELLET_DR', TRIM(lines(ii)))
  ENDDO

END SUBROUTINE LOG_EQ

SUBROUTINE LOG_PROF(te0,te1,den0,den1,rho_ped,te_ped)

  REAL(KIND=rspec), INTENT(IN) :: &
    te0, te1, den0, den1, rho_ped, te_ped

  CHARACTER(len=80) :: lines(6)
  INTEGER :: ii

  IF(.NOT. LOG_ENABLED(LOG_DEBUG)) RETURN

  WRITE(lines,'(a,es14.6,5(/,a,1x,es14.6))') &
    'Central electron temperature (te0) [keV]: ', te0, &
    'Separatrix electron temperature (te1) [keV]: ', te1, &
    'Central electron density (ne0) [1/m**3]: ', den0, &
    'Separatrix electron density (ne1) [1/m**3]: ', den1, &
    'Pedestal location in rho [-]: ', rho_ped, &
    'Pedestal electron temperature (pedte) [keV]: ', te_ped

  DO ii=1,SIZE(lines)
    CALL LOG_MSG(LOG_DEBUG, 'PELLET_DR', TRIM(lines(ii)))
  ENDDO

END SUBROUTINE LOG_PROF

! SUBROUTINE LOG_DRIFT()

END MODULE PELLET_LOG_MOD