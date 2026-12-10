MODULE PELLET_LOG_MOD
!! Print relevant PELLET run information to screen.
!!
!! ## Overview
!! 
!! `PELLET_LOG_MOD` can be used to output a number of parameters
!! from the nml_pellet.dat namelist file. This can be printed to screen
!! or redirected separately using the standard e.g.,
!! ./xpellet > pellet.out 2> pellet.err
!!
!! ## To-Dos
!!
!! - beam parameter section.
!! - pedestal parameters (k_ped=1).
!! - PRL parameters (semi-done).
!! - gradB drift parameters.
!! - run tracker.
!! - results summary.
!! - output filenames. 
!! - proper warnings/error messages where needed. 

USE ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT, ERROR_UNIT
USE SPEC_KIND_MOD
IMPLICIT NONE

CONTAINS

  SUBROUTINE LOG_HEADER(cn_tmp,cn_runid,cn_device)
    !! Obligatory obnoxious header
    CHARACTER(len=*), INTENT(IN) :: &
      cn_tmp,cn_runid,cn_device

    CHARACTER(len=256) :: id_line

    WRITE(OUTPUT_UNIT,'(a)') REPEAT('=',80)

    WRITE(OUTPUT_UNIT,'(a)') &
      '|                        ___    ____    _   _   _                                |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                       / _ \  |  _  \ | \ | | | |                               |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                      | | | | | ( )_/ |  \| | | |                               |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                      | |_| | | |\ \  | |\  | | |___                            |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                       \___/  |_| \_\ |_| \_| |_____|                           |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                                                                                |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|            _____     ______   _        _        ______   _______               |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|           |  __ \   |  ____| | |      | |      |  ____| |__   __|              |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|           | |__) |  | |__    | |      | |      | |__       | |                 |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|           |  ___/   |  __|   | |      | |      |  __|      | |                 |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|           | |       | |____  | |____  | |____  | |____     | |                 |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|           |_|       |______| |______| |______| |______|    |_|                 |'
    WRITE(OUTPUT_UNIT,'(a)') &
      '|                                                                                |'

    CALL WRITE_HEADER_LINE("ORNL's pellet ablation and deposition code")
    CALL WRITE_HEADER_LINE(' ')

    id_line = 'Namelist: '//TRIM(cn_tmp)// &
              '    Run ID: '//TRIM(cn_runid)// &
              '    Device: '//TRIM(cn_device)
              

    IF(LEN_TRIM(id_line) <= 78) THEN
      CALL WRITE_HEADER_LINE(TRIM(id_line))
    ELSE
      CALL WRITE_HEADER_LINE('Namelist: '//TRIM(cn_tmp))
      CALL WRITE_HEADER_LINE('Run ID: '//TRIM(cn_runid))
      CALL WRITE_HEADER_LINE('Device: '//TRIM(cn_device))
    ENDIF

    WRITE(OUTPUT_UNIT,'(a)') REPEAT('=',80)
    WRITE(OUTPUT_UNIT,'(a)') ''

  END SUBROUTINE LOG_HEADER

  SUBROUTINE WRITE_HEADER_LINE(text)

    CHARACTER(len=*), INTENT(IN) :: text

    INTEGER, PARAMETER :: inside_width = 78
    CHARACTER(len=inside_width) :: line
    CHARACTER(len=LEN(text)) :: clean_text

    INTEGER :: n,start

    line = ' '
    clean_text = ADJUSTL(text)

    n = MIN(LEN_TRIM(clean_text),inside_width)

    IF(n > 0) THEN
      start = (inside_width-n)/2 + 1
      line(start:start+n-1) = clean_text(1:n)
    ENDIF

    WRITE(OUTPUT_UNIT,'(a)') '|'//line//'|'

  END SUBROUTINE WRITE_HEADER_LINE

  SUBROUTINE LOG_SECTION(title)
    !! Output section title
    CHARACTER(len=*), INTENT(IN) :: &
    title

    WRITE(OUTPUT_UNIT,'(/,1x,a/)') TRIM(title)

  END SUBROUTINE LOG_SECTION

  SUBROUTINE LOG_EQUILIBRIUM(k_equil,cn_eq,r0,a0,bt0,cur,q0,q1,e0,e1,d1,s0)
    !! Output equilibrium parameters
    INTEGER, INTENT(IN) :: &
    k_equil
    CHARACTER(len=64), INTENT(IN) :: &
    cn_eq
    REAL(KIND=rspec), INTENT(IN) :: &
    r0,a0,s0,e0,e1,d1,bt0,cur,q0,q1

    CALL LOG_SECTION('EQUILIBRIUM')

    WRITE(OUTPUT_UNIT,'(3x,a,t42,a)') &
      'Equilibrium source', TRIM(EQUILIBRIUM_SOURCE(k_equil))
    IF(k_equil /= 0) THEN
      WRITE(OUTPUT_UNIT,'(3x,a,t42,a)') &
        'Equilibrium file',TRIM(cn_eq)
    ENDIF

    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Major/minor radius [m]', r0, a0
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Toroidal magnetic field [T]', bt0
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Toroidal plasma current [MA]', cur
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Safety factor axis/edge [-]', q0, q1
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Elongation axis/edge [-]', e0, e1
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Triangularity edge [-]', d1
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Axis shift [-]', s0

  END SUBROUTINE LOG_EQUILIBRIUM

  SUBROUTINE LOG_PLASMA_PROFILES(k_readd,cn_prof,ne_axis,ne_edge,te_axis,te_edge)
    !! Output plasma profile option and parameters
    INTEGER, INTENT(IN) :: &
    k_readd
    CHARACTER(len=64), INTENT(IN) :: &
    cn_prof
    REAL(KIND=rspec), INTENT(IN) :: &
    ne_axis,ne_edge,te_axis,te_edge

    CALL LOG_SECTION('PLASMA PROFILES')

    WRITE(OUTPUT_UNIT,'(3x,a,t42,a)') &
      'Profile source', TRIM(PLASMA_PROFILE_SOURCE(k_readd))
    
    SELECT CASE(k_readd)

    CASE(0)
      WRITE(OUTPUT_UNIT,'(3x,a,t45,2es14.5)') &
      'Density input den0/den1 [m^-3]', &
      ne_axis,ne_edge

    WRITE(OUTPUT_UNIT,'(3x,a,t45,2es14.5)') &
      'Temperature input te0/te1 [keV]', &
      te_axis,te_edge

    CASE(1)
      WRITE(OUTPUT_UNIT,'(3x,a,t45,a)') &
        'Profile file',TRIM(cn_prof)

      WRITE(OUTPUT_UNIT,'(3x,a,t45,2es14.5)') &
        'Density axis/outer core [m^-3]', &
        ne_axis,ne_edge

      WRITE(OUTPUT_UNIT,'(3x,a,t45,2es14.5)') &
        'Temperature axis/outer core [keV]', &
        te_axis,te_edge

    END SELECT

  END SUBROUTINE LOG_PLASMA_PROFILES

  SUBROUTINE LOG_PELLET_PARAMS(amu_pel,r_pel,v_pel,k_seg_p,rseg_p)
    !! Output pellet parameters
    REAL(KIND=rspec), INTENT(IN) :: &
    amu_pel,r_pel,v_pel,rseg_p(3,2)
    INTEGER, INTENT(IN) :: &
    k_seg_p

    CALL LOG_SECTION('PELLET PARAMETERS')

    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Pellet mass [amu]    ', amu_pel
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Initial pellet radius [m]    ', r_pel
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Pellet injection velocity [m/s]    ', v_pel

    WRITE(OUTPUT_UNIT,'(3x,a,t42,a)') &
      'Pellet injection coordinate system', TRIM(INJECTION_COORDS(k_seg_p))
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Launch point', rseg_p(:,1)
    WRITE(OUTPUT_UNIT,'(3x,a,2es14.5)') &
      'Target point', rseg_p(:,2)

  END SUBROUTINE LOG_PELLET_PARAMS

  SUBROUTINE LOG_RUN_STEP(description,status,elapsed)
    !! Print updates at some step during simulation
    CHARACTER(len=*), INTENT(IN) :: &
    description,status
    REAL(KIND=rspec), INTENT(IN), OPTIONAL :: elapsed
    CHARACTER(len=64) :: status_text

    IF(PRESENT(elapsed)) THEN
      WRITE(status_text,'(a," in ",f8.3," s")') &
        TRIM(status),elapsed
    ELSE
      status_text = status
    ENDIF

    WRITE(OUTPUT_UNIT,'(3x,a,t52,a)') &
      TRIM(description),TRIM(status_text)

  END SUBROUTINE LOG_RUN_STEP

  SUBROUTINE LOG_OUTPUT_FILES(description,cn_tmp)
    !! Print output filenames
    CHARACTER(len=*), INTENT(IN) :: &
    description
    CHARACTER(len=64), INTENT(IN) :: &
    cn_tmp

    WRITE(OUTPUT_UNIT,'(3x,a,t42,a)') &
        description,TRIM(cn_tmp)

  END SUBROUTINE LOG_OUTPUT_FILES

  SUBROUTINE LOG_PRL_WARNING(k_prl)
    !! PRL module isn't really used, this will warn if k_prl == 1 (on)
    INTEGER, INTENT(IN) :: k_prl

    IF(k_prl == 0) RETURN

    WRITE(ERROR_UNIT,'(/,a)') REPEAT('!',72)
    WRITE(ERROR_UNIT,'(a)')   'CAUTION: PRL MODEL ENABLED'
    WRITE(ERROR_UNIT,'(a,i0)') '  Selected value: k_prl = ',k_prl
    WRITE(ERROR_UNIT,'(a)')   '  The PRL implementation is currently in hospital.'
    WRITE(ERROR_UNIT,'(a)')   REPEAT('!',72)
    WRITE(ERROR_UNIT,'(a)')   ''

    FLUSH(ERROR_UNIT)

  END SUBROUTINE LOG_PRL_WARNING

  SUBROUTINE LOG_WARNING(message)

    CHARACTER(len=*), INTENT(IN) :: message

    WRITE(ERROR_UNIT,'(a)') &
      'WARNING: '//TRIM(message)

    FLUSH(ERROR_UNIT)

  END SUBROUTINE LOG_WARNING

  SUBROUTINE LOG_ERROR(message)

    CHARACTER(len=*), INTENT(IN) :: message

    WRITE(ERROR_UNIT,'(a)') &
      'ERROR: '//TRIM(message)

    FLUSH(ERROR_UNIT)

  END SUBROUTINE LOG_ERROR

  PURE FUNCTION EQUILIBRIUM_SOURCE(k_equil) RESULT(name)
    !! Return selected MHD equilibrium/geometry option
    INTEGER, INTENT(IN) :: k_equil
    CHARACTER(len=64) :: name

    SELECT CASE(k_equil)
    CASE(0); name = 'Simple approximation'
    CASE(1); name = 'Read 2D/3D inverse coordinate file'
    CASE(2); name = 'Read EFIT (g)eqdsk equilibrium file'
    CASE DEFAULT
      name = 'Unknown/invalid selection'
    END SELECT

  END FUNCTION EQUILIBRIUM_SOURCE

  PURE FUNCTION ABLATION_MODEL(k_pel) RESULT(name)
    !! Return selected ablation model.
    INTEGER, INTENT(IN) :: k_pel
    CHARACTER(len=32) :: name

    SELECT CASE(k_pel)
    CASE(0);  name = 'Reference NGS'
    CASE(1);  name = 'Milora NGS'
    CASE(2);  name = 'NGPS'
    CASE(3);  name = 'Macaulay'
    CASE(4);  name = 'Kuteev'
    CASE(5);  name = 'Parks'
    CASE(6);  name = 'Parks arbitrary-Q'
    CASE(10); name = 'Parks impurity'
    CASE(11); name = 'Kuteev impurity'
    CASE(12); name = 'Parks impurity 2012'
    CASE DEFAULT
      name = 'Unknown/invalid selection'
    END SELECT

  END FUNCTION ABLATION_MODEL

  PURE FUNCTION PLASMA_PROFILE_SOURCE(k_readd) RESULT(name)
    !! Return selected profile type selection
    INTEGER, INTENT(IN) :: k_readd
    CHARACTER(len=64) :: name

    SELECT CASE(k_readd)
    CASE(0); name = 'Profiles constructed from namelist input'
    CASE(1); name = 'Profiles read from text file'
    CASE DEFAULT
      name = 'Unknown/invalid selection'
    END SELECT

  END FUNCTION PLASMA_PROFILE_SOURCE

  PURE FUNCTION INJECTION_COORDS(k_seg_p) RESULT(name)
    !! Return selected coordinate system for injection launch and target points
    INTEGER, INTENT(IN) :: k_seg_p
    CHARACTER(len=64) :: name

    SELECT CASE(k_seg_p)
    CASE(0); name = '[R,phi,Z]'
    CASE(1); name = '[rho,zeta,theta]'
    CASE(2); name = '[x,y,z]'
    CASE DEFAULT 
      name = 'Unknown/invalid selection'
    END SELECT

  END FUNCTION INJECTION_COORDS

  PURE FUNCTION ON_OFF(enabled) RESULT(name)
    LOGICAL, INTENT(IN) :: enabled
    CHARACTER(len=3) :: name

    IF(enabled) THEN
      name = 'ON'
    ELSE
      name = 'OFF'
    ENDIF
  END FUNCTION ON_OFF


END MODULE PELLET_LOG_MOD