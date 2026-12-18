!> @brief USER PRESCRIBES THE FREE SURFACE ELEVATION FOR LEVEL IMPOSED
!!        LIQUID BOUNDARIES.
!!
!! @param[in]     I  NUMBER OF LIQUID BOUNDARY
!! @param[in]     N  GLOBAL NUMBER OF POINT
!!                   IN PARALLEL NUMBER IN THE ORIGINAL MESH
!! @param[in,out] SL FREE SURFACE ELEVATION
      SUBROUTINE USER_SL
     &(I , N, SL)
!
      USE BIEF
      USE DECLARATIONS_SPECIAL
      USE DECLARATIONS_TELEMAC
      USE DECLARATIONS_TELEMAC2D
      USE INTERFACE_TELEMAC2D, EX_USER_SL => USER_SL, EX_SL => SL
!
      IMPLICIT NONE
!
!+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+
!
      INTEGER, INTENT(IN) :: I,N
      DOUBLE PRECISION, INTENT(INOUT) :: SL
!
!+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+
!
!
!-----------------------------------------------------------------------
!
! START TIGER
!
      INTEGER NH
      DOUBLE PRECISION TIR, PI, TM2, SLRR
      LOGICAL, SAVE :: FIRST_CALL=.TRUE.
      IF (FIRST_CALL) THEN
        WRITE(*,*) 'DEMETER ','TIDE AT0',AT0
        FIRST_CALL=.FALSE.
      ENDIF
!
!     TIDAL RANGE (M)
      TIR = 5.D0
!
!     PI
      PI = 4.D0 * ATAN(1.D0)
!
!     M2 TIDAL PERIOD (S)
      TM2 = (12.D0 * 60.D0 + 25.D0) * 60.D0
!
!     SEA LEVEL RISE RATE (M/YR)
      SLRR = 5.D-3

!     NUMBER OF TIDAL CYCLES IN ONE MORPHOLOGICAL YEAR
      NH = 1
!
!     SURFACE LEVEL AT THE BOUNDARY
      SL = .5D0 * TIR * SIN(2.D0 * PI * AT / TM2)
     &   + SLRR * AT0 / (NH * TM2)
!
! END TIGER
      RETURN
      END
