PROGRAM MAIN_cmf_cama
!==========================================================
!* PURPOSE: CaMa-Flood as the river model of the LFRic coupled model
!
! As MAIN_cmf_oasis (src/OASIS) of CaMa-Flood, which receives the surface and sub-surface
! runoff, plus the sending of the river discharge to the ocean (CAMA_SEND_MOD). The exchanges
! are in the order of the JULES river model: at every coupling time the discharge is sent first
! and then the runoff is received, which the SEQ values of the namcouple depend on.
!==========================================================
USE PARKIND1,                ONLY: JPRB, JPIM
USE YOS_CMF_INPUT,           ONLY: NXIN, NYIN, DT, DTIN, LOGNAM, LRESTART, LSTOONLY
USE YOS_CMF_TIME,            ONLY: NSTEPS
USE YOS_CMF_PROG,            ONLY: D2RIVOUT, D2FLDOUT, D2RIVOUT_PRE, D2FLDOUT_PRE, D2RUNOFF, D2ROFSUB
USE YOS_CMF_INPUT,           ONLY: RMIS
USE CMF_DRV_CONTROL_MOD,     ONLY: CMF_DRV_INPUT, CMF_DRV_INIT, CMF_DRV_END
USE CMF_DRV_ADVANCE_MOD,     ONLY: CMF_DRV_ADVANCE
USE CMF_CTRL_FORCING_MOD,    ONLY: CMF_FORCING_PUT
USE CMF_CTRL_OASIS_MOD,      ONLY: CMF_OASIS_INPUT, CMF_OASIS_INIT, CMF_OASIS_FORCING_GET, CMF_OASIS_END
USE CAMA_SEND_MOD,           ONLY: CAMA_SEND_DEFINE, CAMA_SEND_MAP, CAMA_SEND_PUT
!$ USE OMP_LIB
IMPLICIT NONE
INTEGER(KIND=JPIM)              :: ISTEP              ! total time step
INTEGER(KIND=JPIM)              :: ISTEPADV           ! time steps per runoff coupling interval
REAL(KIND=JPRB),ALLOCATABLE     :: ZBUFF(:,:,:)       ! Buffer to store forcing runoff
!================================================

!*** 0. OASIS & MPI initialization (replaces CMF_MPI_INIT), and the variable that is sent
CALL CMF_OASIS_INPUT
CALL CAMA_SEND_DEFINE

!*** 1a. Namelist handling
CALL CMF_DRV_INPUT

!*** 1b. INITIALIZATION (CMF_OASIS_INIT ends the OASIS definition phase)
CALL CMF_DRV_INIT
CALL CMF_OASIS_INIT
CALL CAMA_SEND_MAP

!* A binary restart does not restore the outflow of the current time step, which is what the
!  first exchange sends. The outflow of the previous time step is that value, as the netCDF
!  restart of CaMa-Flood restores it.
IF( LRESTART .AND. .NOT. LSTOONLY )THEN
  D2RIVOUT=D2RIVOUT_PRE
  D2FLDOUT=D2FLDOUT_PRE
ENDIF

!*** 1c. allocate data buffer for input forcing
ALLOCATE(ZBUFF(NXIN,NYIN,2))

!================================================
!*** 2. MAIN TEMPORAL LOOP / TIME-STEP (NSTEPS calculated by DRV_INIT)
!   The runoff coupling period in the namcouple must equal DTIN (IFRQ_INP).
ISTEPADV=INT(DTIN/DT,JPIM)
DO ISTEP=1,NSTEPS
  WRITE(LOGNAM,'(a,i6)') '[MAIN_cmf_cama] Time step: ', ISTEP
  IF( MOD(ISTEP-1,ISTEPADV)==0 )THEN
    !*  2a Send the river discharge to the ocean, then receive runoff from the land surface model
    CALL CAMA_SEND_PUT(INT((ISTEP-1)*DT,JPIM))
    CALL CMF_OASIS_FORCING_GET(INT((ISTEP-1)*DT,JPIM), ZBUFF(:,:,:))
    !*  2b Interpolate runoff & send to CaMa-Flood
    CALL CMF_FORCING_PUT(ZBUFF(:,:,:))
    !*  2b' Once a day, log the runoff received and the runoff given to the rivers
    IF( MOD(INT((ISTEP-1)*DT,JPIM),86400)==0 )THEN
      WRITE(LOGNAM,'(a,i8,4(es12.4),2i9)') '[MAIN_cmf_cama] runoff: time [s], received max [kg/m2/s] (surface, sub-surface), '// &
        & 'applied to rivers [m3/s] (surface, sub-surface), points with runoff, missing: ', INT((ISTEP-1)*DT,JPIM), &
        & MAXVAL(ZBUFF(:,:,1),MASK=ZBUFF(:,:,1)/=RMIS), MAXVAL(ZBUFF(:,:,2),MASK=ZBUFF(:,:,2)/=RMIS), &
        & SUM(D2RUNOFF), SUM(D2ROFSUB), COUNT(ZBUFF(:,:,1)>0._JPRB), COUNT(ZBUFF(:,:,1)==RMIS)
    ENDIF
  ENDIF

  !*  2c  Advance CaMa-Flood model
  CALL CMF_DRV_ADVANCE(1)
ENDDO
!================================================

!*** 3. Finalize
DEALLOCATE(ZBUFF)
CALL CMF_DRV_END
CALL CMF_OASIS_END   !! also finalises MPI

END PROGRAM MAIN_cmf_cama
