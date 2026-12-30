MODULE LOG_MOD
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
!! - results summary.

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

    CALL LOG_HEADER_LINE("ORNL's pellet ablation and deposition code")
    CALL LOG_HEADER_LINE(' ')

    id_line = 'Namelist: '//TRIM(cn_tmp)// &
              '    Run ID: '//TRIM(cn_runid)// &
              '    Device: '//TRIM(cn_device)
              

    IF(LEN_TRIM(id_line) <= 78) THEN
      CALL LOG_HEADER_LINE(TRIM(id_line))
    ELSE
      CALL LOG_HEADER_LINE('Namelist: '//TRIM(cn_tmp))
      CALL LOG_HEADER_LINE('Run ID: '//TRIM(cn_runid))
      CALL LOG_HEADER_LINE('Device: '//TRIM(cn_device))
    ENDIF

    WRITE(OUTPUT_UNIT,'(a)') REPEAT('=',80)
    WRITE(OUTPUT_UNIT,'(a)') ''

  END SUBROUTINE LOG_HEADER

  SUBROUTINE LOG_HEADER_LINE(text)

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

  END SUBROUTINE LOG_HEADER_LINE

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
      'Toroidal plasma current [A]', cur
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
    WRITE(OUTPUT_UNIT,'(3x,a,t36,3es14.5)') &
      'Launch point', rseg_p(:,1)
    WRITE(OUTPUT_UNIT,'(3x,a,t36,3es14.5)') &
      'Target point', rseg_p(:,2)

  END SUBROUTINE LOG_PELLET_PARAMS

  SUBROUTINE LOG_DRIFT( &
    k_drift,v_pel,r_pel,ne_axis,te_axis,te_ped, &
    alpha,lambda,a0,r0,bt0,kappa,q_edge,del_drift, &
    N_TOT,N_LOST,N_BAL)

    INTEGER, INTENT(IN) :: k_drift

    REAL(KIND=rspec), INTENT(IN) :: &
      v_pel,r_pel,ne_axis,te_axis,te_ped, &
      alpha,lambda,a0,r0,bt0,kappa,q_edge,del_drift
      

    REAL(KIND=rspec), INTENT(IN), OPTIONAL :: &
      N_TOT,N_LOST,N_BAL

    CALL LOG_SECTION('DRIFT')

    WRITE(OUTPUT_UNIT,'(3x,a,t43,a)') &
      'Drift model',TRIM(DRIFT_MODEL_NAME(k_drift))

    SELECT CASE(k_drift)

    CASE(0)

      WRITE(OUTPUT_UNIT,'(3x,a,t43,a)') &
        'Status','No drift applied'


    CASE(1)

      WRITE(OUTPUT_UNIT,'(3x,a,t43,a)') &
        'Status','Unavailable; results are not valid'

      CALL LOG_WARNING( &
        'Parks drift model is selected but is not currently operational.')


    CASE(2)

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Reference'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        'Baylor et al., Nuclear Fusion 47, 1598 (2007)'

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Scaling'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        'Delta R ~ B^(-0.15) Te0^(-0.13) Teped^(0.5)'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        '          r_pel^(0.76) q_edge^(-0.15)'

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Parameters'
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Toroidal magnetic field [T]',bt0
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Axis electron temperature [keV]',te_axis
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Pedestal electron temperature [keV]',te_ped
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Pellet radius [m]',r_pel
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Edge safety factor [-]',q_edge

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Result'
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Major-radius drift distance [m]',del_drift


    CASE(3)

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Reference'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        'Koechl et al., EUROfusion Preprint'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        'EFDA-JET-PR(12)57 (2012), Eq. 7.1 and Table 4'

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Scaling'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        'Delta R = C1 (v_p/100)^C2 r_p^C3 ne0^C4 Te0^C5'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        '          (| |alpha| - C6 | + C8)^C7'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        '          (1 - Lambda)^C9 a0^C10 R0^C11'
      WRITE(OUTPUT_UNIT,'(6x,a)') &
        '          B0^C12 kappa^C13'

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Parameters'
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Pellet velocity [m/s]',v_pel
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Pellet radius [mm]',r_pel*1.0e3_rspec
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Axis electron density [10^19 m^-3]', &
        ne_axis*1.0e-19_rspec
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Axis electron temperature [keV]',te_axis
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Injection angle [rad]',alpha
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Impact parameter [-]',lambda
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Minor radius [m]',a0
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Major radius [m]',r0
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Toroidal magnetic field [T]',bt0
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Edge elongation [-]',kappa

      WRITE(OUTPUT_UNIT,'(3x,a)') ''
      WRITE(OUTPUT_UNIT,'(3x,a)') 'Result'
      WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Major-radius drift distance [m]',del_drift


    CASE DEFAULT

      WRITE(OUTPUT_UNIT,'(3x,a,t43,i0)') &
        'Invalid k_drift value',k_drift

    END SELECT

    IF(k_drift == 2 .OR. k_drift == 3) THEN
      IF(PRESENT(N_TOT)) WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Ablated particles [-]',N_TOT
      IF(PRESENT(N_LOST)) WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Particles lost outside the domain [-]',N_LOST
      IF(PRESENT(N_BAL)) WRITE(OUTPUT_UNIT,'(6x,a,t45,es14.5)') &
        'Particle balance residual [-]',N_BAL
    ENDIF

  END SUBROUTINE LOG_DRIFT

  SUBROUTINE LOG_RESULTS(pel_ions,rpen,frpen,fvpen,del_drift)
    !! Print final results
    REAL(KIND=rspec), INTENT(IN) :: &
    pel_ions,rpen,frpen,fvpen,del_drift

    CALL LOG_SECTION('RESULTS')

    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Number of pellet ions', pel_ions
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Distance penetrated [m]', rpen
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Fractional distance penetrated', frpen
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'Fractional volume penetrated', fvpen
    WRITE(OUTPUT_UNIT,'(3x,a,es14.5)') &
      'GradB drift distance [m]', del_drift

  END SUBROUTINE LOG_RESULTS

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

  PURE FUNCTION DRIFT_MODEL_NAME(k_drift) RESULT(name)
    !! Return name of selected gradB drift model
    INTEGER, INTENT(IN) :: &
    k_drift
    CHARACTER(len=64) :: name

    SELECT CASE(k_drift)
    CASE(0); name = 'GradB drift disabled'
    CASE(1); name = 'Parks scaling [in hospital]'
    CASE(2); name = 'DIII-D scaling'
    CASE(3); name = 'HPI2 scaling'
    CASE DEFAULT
      name = 'Unknown/invalid selection'
    END SELECT

  END FUNCTION DRIFT_MODEL_NAME 

  PURE FUNCTION ON_OFF(enabled) RESULT(name)
    LOGICAL, INTENT(IN) :: enabled
    CHARACTER(len=3) :: name

    IF(enabled) THEN
      name = 'ON'
    ELSE
      name = 'OFF'
    ENDIF
  END FUNCTION ON_OFF


END MODULE LOG_MOD