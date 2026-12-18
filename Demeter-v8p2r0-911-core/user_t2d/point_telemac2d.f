! POINT_TELEMAC2D allocates and registers PRIVE natively.
! Check the actual partition and the read status after initialization.
      SUBROUTINE DEMETER_CHECK_STORAGE
      USE DEMETER_SLOTS
      USE DECLARATIONS_TELEMAC2D, ONLY: VARSOR,NPOIN,TROUVE,
     &  SORLEO,PRIVE1,PRIVE2,PRIVE3
      IMPLICIT NONE
      INTEGER J
      IF (VARSOR%N.LT.ICOV) ERROR STOP 'VARSOR too small'
      DO J=ITH,ICOV
        IF (.NOT.ASSOCIATED(VARSOR%ADR(J)%P))
     &    ERROR STOP 'Missing private array'
        IF (VARSOR%ADR(J)%P%DIM1.LT.NPOIN)
     &    ERROR STOP 'Private array too short'
        IF (.NOT.SORLEO(J)) ERROR STOP 'Missing graphic output'
        IF (TROUVE(J).NE.1) ERROR STOP 'Missing restart field'
      ENDDO
      WRITE(*,*) 'DEMETER RESTART TH JB COV:',TROUVE(ITH:ICOV),
     &  ' MAX:',MAXVAL(PRIVE1(:NPOIN)),MAXVAL(PRIVE2(:NPOIN)),
     &  MAXVAL(PRIVE3(:NPOIN))
      END
