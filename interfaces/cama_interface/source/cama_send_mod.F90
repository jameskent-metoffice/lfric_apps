MODULE CAMA_SEND_MOD
!==========================================================
!* PURPOSE: Send the river discharge of CaMa-Flood to the ocean through OASIS3-MCT
!
! The OASIS coupler of CaMa-Flood (src/OASIS/cmf_ctrl_oasis_mod.F90) only receives
! runoff. In the LFRic coupled model CaMa-Flood replaces the JULES river model, which
! also sends "outflow_per_river" (kg/s into each of the NEMO rivers). This module sends
! the same field, so neither LFRic nor NEMO need to change.
!
! The CaMa-Flood river mouths are summed into the NEMO river numbers with a map of river
! numbers on the CaMa-Flood grid (one 4 byte integer per grid point, 0: no river).
!
! -- CAMA_SEND_DEFINE : read NCAMASEND, define the partition and the variable
!                       (after CMF_OASIS_INPUT, before CMF_OASIS_INIT ends the definition phase)
! -- CAMA_SEND_MAP    : map the river mouths onto river numbers   (after CMF_DRV_INIT)
! -- CAMA_SEND_PUT    : send the discharge of every river
!
! The namelist is read from the CaMa-Flood namelist file (input_cmf.nam):
!   &NCAMASEND
!     CSENDNAME   = 'outflow_per_river'   ! name of the field in the namcouple
!     CRIVNUMFILE = 'cama_river_number.bin'
!     NRIVERS     = 1650                  ! number of rivers (size of the field in the namcouple)
!     DWATERDENS  = 1000.0                ! water density [kg/m3] to convert m3/s to kg/s
!   /
!
! The OASIS partition of the sent field is serial, so CaMa-Flood must run on one process.
!==========================================================
USE PARKIND1,                ONLY: JPIM, JPRB
USE YOS_CMF_INPUT,           ONLY: LOGNAM
IMPLICIT NONE
PRIVATE
PUBLIC :: CAMA_SEND_DEFINE, CAMA_SEND_MAP, CAMA_SEND_PUT

CHARACTER(LEN=32)               :: CSENDNAME
CHARACTER(LEN=256)              :: CRIVNUMFILE
INTEGER(KIND=JPIM)              :: NRIVERS
REAL(KIND=JPRB)                 :: DWATERDENS
NAMELIST/NCAMASEND/ CSENDNAME, CRIVNUMFILE, NRIVERS, DWATERDENS

INTEGER(KIND=JPIM)              :: ISENDID = -1
INTEGER(KIND=JPIM),ALLOCATABLE  :: I1RIVER(:)       !! river number of each mouth, indexed by 1D sequence
!==========================================================
CONTAINS
!####################################################################
SUBROUTINE CAMA_SEND_DEFINE
! the log file is not open yet: use standard output
USE mod_oasis,               ONLY: oasis_def_partition, oasis_def_var, oasis_out, oasis_real
USE YOS_CMF_INPUT,           ONLY: CSETFILE
USE YOS_CMF_MAP,             ONLY: REGIONALL
USE YOS_CMF_OASIS,           ONLY: ICOMPID
USE CMF_UTILS_MOD,           ONLY: INQUIRE_FID
IMPLICIT NONE
INTEGER(KIND=JPIM)              :: IFID, IOS, IERR, IPART
INTEGER(KIND=JPIM)              :: IGPARAL(3)
INTEGER(KIND=JPIM),PARAMETER    :: IVARNODIMS(2) = [1,1]
INTEGER(KIND=JPIM)              :: IVARSHAPE(2)
!================================================
CSENDNAME  ='outflow_per_river'
CRIVNUMFILE='cama_river_number.bin'
NRIVERS    =0
DWATERDENS =1000._JPRB

IFID=INQUIRE_FID()
OPEN(IFID,FILE=CSETFILE,STATUS="OLD",IOSTAT=IOS)
IF( IOS==0 ) READ(IFID,NML=NCAMASEND,IOSTAT=IOS)
IF( IOS/=0 )THEN
  WRITE(6,*) "CAMA_SEND_DEFINE: cannot read namelist NCAMASEND from ", TRIM(CSETFILE), ", IOSTAT=", IOS
  CALL ABORT_ALL("cannot read NCAMASEND")
ENDIF
CLOSE(IFID)

IF( NRIVERS<1 .OR. DWATERDENS<=0._JPRB ) CALL ABORT_ALL("NCAMASEND: invalid NRIVERS or DWATERDENS")
IF( REGIONALL/=1 ) CALL ABORT_ALL("rivers are sent from one process: CaMa-Flood must run on a single rank")

IGPARAL(1)=0        !! serial partition
IGPARAL(2)=0
IGPARAL(3)=NRIVERS
CALL oasis_def_partition(IPART, IGPARAL, IERR)
IF( IERR/=0 ) CALL ABORT_ALL("oasis_def_partition failed")

IVARSHAPE(:)=[1,NRIVERS]
CALL oasis_def_var(ISENDID, TRIM(CSENDNAME), IPART, IVARNODIMS, oasis_out, IVARSHAPE, oasis_real, IERR)
IF( IERR/=0 .OR. ISENDID<0 ) CALL ABORT_ALL("oasis_def_var failed: "//TRIM(CSENDNAME)//" must be in the namcouple")
WRITE(6,*) "CAMA_SEND_DEFINE: ", TRIM(CSENDNAME), ", rivers: ", NRIVERS

CONTAINS
SUBROUTINE ABORT_ALL(CMSG)
USE mod_oasis,               ONLY: oasis_abort
CHARACTER(LEN=*),INTENT(IN)     :: CMSG
CALL oasis_abort(ICOMPID, 'CAMA_SEND_MOD', TRIM(CMSG))
END SUBROUTINE ABORT_ALL
END SUBROUTINE CAMA_SEND_DEFINE
!####################################################################


!####################################################################
SUBROUTINE CAMA_SEND_MAP
! find the river number of every river mouth of CaMa-Flood
USE YOS_CMF_INPUT,           ONLY: NX, NY
USE YOS_CMF_MAP,             ONLY: NSEQRIV, NSEQALL, I1SEQX, I1SEQY
USE YOS_CMF_OASIS,           ONLY: ICOMPID
USE CMF_UTILS_MOD,           ONLY: INQUIRE_FID
USE mod_oasis,               ONLY: oasis_abort
IMPLICIT NONE
INTEGER(KIND=JPIM),ALLOCATABLE  :: I2RIVER(:,:)
INTEGER(KIND=JPIM)              :: IFID, IOS, ISEQ, IX, IY, IRIV, NUNMAP
INTEGER(KIND=8)                 :: NBYTES
!================================================
INQUIRE(FILE=TRIM(CRIVNUMFILE), SIZE=NBYTES)
IF( NBYTES/=4_8*NX*NY )THEN
  CALL oasis_abort(ICOMPID, 'CAMA_SEND_MOD', 'river number file '//TRIM(CRIVNUMFILE)//' is not NX*NY 4 byte integers')
ENDIF

ALLOCATE(I2RIVER(NX,NY))
IFID=INQUIRE_FID()
OPEN(IFID,FILE=TRIM(CRIVNUMFILE),ACCESS='STREAM',FORM='UNFORMATTED',STATUS='OLD',ACTION='READ',IOSTAT=IOS)
IF( IOS==0 ) READ(IFID,IOSTAT=IOS) I2RIVER
IF( IOS/=0 ) CALL oasis_abort(ICOMPID, 'CAMA_SEND_MOD', 'cannot read '//TRIM(CRIVNUMFILE))
CLOSE(IFID)

ALLOCATE(I1RIVER(NSEQRIV+1:NSEQALL))
I1RIVER(:)=0
NUNMAP=0
DO ISEQ=NSEQRIV+1, NSEQALL
  IX=I1SEQX(ISEQ)
  IY=I1SEQY(ISEQ)
  IRIV=I2RIVER(IX,IY)
  IF( IRIV>=1 .AND. IRIV<=NRIVERS )THEN
    I1RIVER(ISEQ)=IRIV
  ELSE
    NUNMAP=NUNMAP+1
  ENDIF
ENDDO
DEALLOCATE(I2RIVER)
WRITE(LOGNAM,*) "CAMA_SEND_MAP: river mouths, not mapped to a river: ", NSEQALL-NSEQRIV, NUNMAP
WRITE(6,*)      "CAMA_SEND_MAP: river mouths, not mapped to a river: ", NSEQALL-NSEQRIV, NUNMAP
END SUBROUTINE CAMA_SEND_MAP
!####################################################################


!####################################################################
SUBROUTINE CAMA_SEND_PUT(KTIME)
! send the discharge of every river [kg/s]: river and floodplain outflow of the mouths
USE mod_oasis,               ONLY: oasis_put, oasis_abort, oasis_sent, oasis_loctrans, oasis_torest, &
                                 & oasis_output, oasis_sentout, oasis_torestout, oasis_waitgroup, oasis_ok
USE mod_oasis_kinds,         ONLY: ip_realwp_p
USE YOS_CMF_MAP,             ONLY: NSEQRIV, NSEQALL
USE YOS_CMF_PROG,            ONLY: D2RIVOUT, D2FLDOUT
USE YOS_CMF_OASIS,           ONLY: ICOMPID
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)   :: KTIME              !! time since start of run [s]
REAL(KIND=ip_realwp_p)          :: ZOUT(NRIVERS)
INTEGER(KIND=JPIM)              :: ISEQ, IRIV, IERR
!================================================
ZOUT(:)=0._ip_realwp_p
DO ISEQ=NSEQRIV+1, NSEQALL
  IRIV=I1RIVER(ISEQ)
  IF( IRIV>0 )THEN
    ZOUT(IRIV)=ZOUT(IRIV)+REAL(D2RIVOUT(ISEQ,1)+D2FLDOUT(ISEQ,1),ip_realwp_p)*REAL(DWATERDENS,ip_realwp_p)
  ENDIF
ENDDO

CALL oasis_put(ISENDID, KTIME, ZOUT, IERR)
IF( IERR/=oasis_sent .AND. IERR/=oasis_loctrans .AND. IERR/=oasis_torest .AND. IERR/=oasis_output .AND. &
  & IERR/=oasis_sentout .AND. IERR/=oasis_torestout .AND. IERR/=oasis_waitgroup .AND. IERR/=oasis_ok )THEN
  WRITE(LOGNAM,*) "CAMA_SEND_PUT: oasis_put error for ", TRIM(CSENDNAME), ", IERR=", IERR
  CALL oasis_abort(ICOMPID, 'CAMA_SEND_MOD', 'oasis_put failed for '//TRIM(CSENDNAME))
ENDIF
END SUBROUTINE CAMA_SEND_PUT
!####################################################################

END MODULE CAMA_SEND_MOD
