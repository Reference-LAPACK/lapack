*> \brief \b DERRTR_MOD
*>
*> \par Purpose:
*  =============
*>
*> \verbatim
*> DERRTR_MOD tests the error exits of DTRSM_MOD, DTRSM_LVL2_MOD,
*> DTRTRI_MOD and DTRTI2_MOD using LAPACK's testing XERBLA and
*> CHKXER. The full modified routine name is expected in XERBLA,
*> not the name of the original BLAS or LAPACK routine.
*> For inverse routines, also check INFO=-INFOT. Zero diagonal
*> entries are valid data and are tested by DCHKTR_MOD instead.
*> Each call changes just one argument from a valid baseline.
*> \endverbatim
*>
*> \param[in] PATH
*> \verbatim
*>          PATH is CHARACTER*3, the LAPACK test path (DTM).
*> \endverbatim
*> \param[in] NUNIT
*> \verbatim
*>          NUNIT is INTEGER, the output unit number.
*> \endverbatim
*> \param[out] NERRS
*> \verbatim
*>          NERRS is INTEGER, the number of failing error-exit cases.
*> \endverbatim
*> \ingroup double_lin
*  =====================================================================
      SUBROUTINE DERRTR_MOD( PATH, NUNIT, NERRS )
      IMPLICIT NONE
*     .. Scalar Arguments ..
      CHARACTER*3        PATH
      INTEGER            NUNIT, NERRS
*     .. Local Scalars ..
      CHARACTER          SIDE, UPLO, TRANS, DIAG
      INTEGER            I, IR, M, N, LDA, LDB, INFO
*     .. Local Arrays ..
      DOUBLE PRECISION   A(3,3), B(3,3)
      INTEGER            IARGS(10), JARGS(4)
*     .. Scalars in Common ..
      LOGICAL            LERR, OK
      CHARACTER*32       SRNAMT
      INTEGER            INFOT, NOUT
*     .. Common blocks ..
      COMMON             / INFOC / INFOT, NOUT, OK, LERR
      COMMON             / SRNAMC / SRNAMT
*     .. External Subroutines ..
      EXTERNAL           CHKXER, ALAESM, DTRSM_MOD, DTRSM_LVL2_MOD,
     $                   DTRTRI_MOD, DTRTI2_MOD
*     .. Data statements ..
*     The two extra solve cases distinguish the SIDE-dependent LDA
*     and validation before the quick return for a zero dimension.
      DATA IARGS / 1, 2, 3, 4, 5, 6, 9, 9, 11, 11 /
      DATA JARGS / 1, 2, 3, 5 /
*     .. Executable Statements ..
      NOUT = NUNIT
      WRITE( NOUT, FMT = * )
      NERRS = 0
      DO IR = 1, 2
         SRNAMT = 'DTRSM_MOD'
         IF( IR.EQ.2 ) SRNAMT = 'DTRSM_LVL2_MOD'
         DO I = 1, 10
            OK = .TRUE.
            LERR = .FALSE.
            INFOT = IARGS(I)
            SIDE = 'L'
            UPLO = 'U'
            TRANS = 'N'
            DIAG = 'N'
            M = 2
            N = 3
            LDA = 3
            LDB = 3
            A = 1.0D0
            B = 2.0D0
            IF( I.EQ.1 ) SIDE = '/'
            IF( I.EQ.2 ) UPLO = '/'
            IF( I.EQ.3 ) TRANS = '/'
            IF( I.EQ.4 ) DIAG = '/'
            IF( I.EQ.5 ) M = -1
            IF( I.EQ.6 ) N = -1
            IF( I.EQ.7 ) LDA = 1
            IF( I.EQ.8 ) THEN
*              LDA=2 would be valid for SIDE='L' but not 'R'.
               SIDE = 'R'
               LDA = 2
            END IF
            IF( I.EQ.9 ) LDB = 1
            IF( I.EQ.10 ) THEN
               N = 0
               LDB = 1
            END IF
            IF( IR.EQ.1 ) THEN
               CALL DTRSM_MOD( SIDE, UPLO, TRANS, DIAG, M, N,
     $                         1.0D0, A, LDA, B, LDB )
            ELSE
               CALL DTRSM_LVL2_MOD( SIDE, UPLO, TRANS, DIAG, M, N,
     $                              1.0D0, A, LDA, B, LDB )
            END IF
            CALL CHKXER( SRNAMT, INFOT, NOUT, LERR, OK )
            IF( .NOT.OK ) THEN
               NERRS = NERRS + 1
               WRITE( NOUT, 9999 ) SRNAMT, I, INFOT
            END IF
         END DO
      END DO
      DO IR = 1, 2
         SRNAMT = 'DTRTRI_MOD'
         IF( IR.EQ.2 ) SRNAMT = 'DTRTI2_MOD'
         DO I = 1, 4
            OK = .TRUE.
            LERR = .FALSE.
            INFOT = JARGS(I)
            UPLO = 'U'
            DIAG = 'N'
            N = 2
            LDA = 3
            A = 1.0D0
            INFO = 0
            IF( I.EQ.1 ) UPLO = '/'
            IF( I.EQ.2 ) DIAG = '/'
            IF( I.EQ.3 ) N = -1
            IF( I.EQ.4 ) LDA = 1
            IF( IR.EQ.1 ) THEN
               CALL DTRTRI_MOD( UPLO, DIAG, N, A, LDA, INFO )
            ELSE
               CALL DTRTI2_MOD( UPLO, DIAG, N, A, LDA, INFO )
            END IF
            CALL CHKXER( SRNAMT, INFOT, NOUT, LERR, OK )
            IF( INFO.NE.-INFOT ) THEN
               WRITE( NOUT, 9998 ) SRNAMT, INFO, -INFOT
               OK = .FALSE.
            END IF
            IF( .NOT.OK ) THEN
               NERRS = NERRS + 1
               WRITE( NOUT, 9999 ) SRNAMT, I, INFOT
            END IF
         END DO
      END DO
      OK = NERRS.EQ.0
      CALL ALAESM( PATH, OK, NOUT )
*     Reset the common block to leave the other test paths unaffected.
      INFOT = 0
      LERR = .FALSE.
      SRNAMT = ' '
      RETURN
 9999 FORMAT( ' Error exit: ', A, ' case=', I2, ' argument=', I2 )
 9998 FORMAT( ' Error exit: ', A, ' INFO=', I6, ' expected=', I6 )
      END
