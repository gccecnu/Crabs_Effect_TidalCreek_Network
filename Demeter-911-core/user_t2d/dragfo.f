!> @brief ADDS THE DRAG FORCE OF VERTICAL STRUCTURES IN THE
!!        MOMENTUM EQUATION.
!!
!! @verbatim
!!  FU IS THEN USED IN THE EQUATION AS FOLLOWS :
!!  DU/DT + U GRAD(U) = - G * GRAD(FREE SURFACE) +..... + FU_IMP * U
!!  AND THE TERM FU_IMP * U IS TREATED IMPLICITLY.
!! @endverbatim
!!
!! @warning USER SUBROUTINE
!!
!! @param[in,out] FUDRAG DRAG FORCE ALONG X
!! @param[in,out] FVDRAG DRAG FORCE ALONG Y
      SUBROUTINE USER_DRAGFO
     &(FUDRAG,FVDRAG)
!
      USE BIEF
      USE DECLARATIONS_TELEMAC2D, ONLY: NPOIN,GRAV,KARMAN,
     &  UN,VN,HN,COV=>PRIVE3
!
      USE DECLARATIONS_SPECIAL
      USE INTERFACE_PARALLEL, ONLY : P_SUM
      IMPLICIT NONE
!
!+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+
!
      TYPE(BIEF_OBJ), INTENT(INOUT) :: FUDRAG,FVDRAG
!
!+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+
!
! START TIGER
!
      INTEGER I
      DOUBLE PRECISION CD, M, D, K, UNORM, CVEG, K0, DK
      LOGICAL, SAVE :: FIRST_CALL=.TRUE.
      IF (FIRST_CALL) THEN
        WRITE(*,*) 'DEMETER ','DRAG MAX COV',MAXVAL(COV(1:NPOIN))
        FIRST_CALL=.FALSE.
      ENDIF
!
!     BULK DRAG COEFFICIENT
      CD = 5.D0
!
!     STEM DENSITY
      M = 658.D0
!
!     STEM DIAMETER
      D = 3.D-3
!
!     STEM HEIGHT
      K0 = 5.9D-1
	  
!     CRAB EFFECT HEIGHT
	  DK = 0.10D0
	  
!     GRAZE HEIGHT
	  K = K0 - DK
!
!     COMPUTE DRAG FORCE AT EACH GRID POINT
      DO I = 1, NPOIN
!
!       Bare and dry nodes exert no vegetation force.
        IF (COV(I).LE.0.D0.OR.HN%R(I).LE.0.D0) THEN
          FUDRAG%R(I)=0.D0
          FVDRAG%R(I)=0.D0
          CYCLE
        ENDIF
!       FLOW VELOCITY NORM AND DIRECTION
        UNORM = SQRT(UN%R(I) * UN%R(I) + VN%R(I) * VN%R(I))
!
!       EQUIVALENT CHEZY COEFFICIENT DUE TO VEGETATION DRAG
        IF(HN%R(I) <= K) THEN
          CVEG = SQRT((2 * GRAV) / (CD * COV(I) * M * D * HN%R(I)))
        ELSE
          CVEG = SQRT((2 * GRAV) / (CD * COV(I) * M * D * K))
     &         + SQRT(GRAV) / KARMAN * LOG(HN%R(I) / K)
        ENDIF
!
!       DRAG FORCE
        FUDRAG%R(I) = -(GRAV * UNORM) / (HN%R(I) * CVEG * CVEG)
        FVDRAG%R(I) = -(GRAV * UNORM) / (HN%R(I) * CVEG * CVEG)
!
      ENDDO
!
!
! END TIGER
      RETURN
      END
