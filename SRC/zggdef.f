*> \brief \b ZGGDEF
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ZGGDEF performs the deflation of K infinite eigenvalues in the
*> generalized eigenvalue problem (A, B).
*> On entry, B is assumed to be singular (without checking), with the
*> K infinite eigenvalues already isolated at the leading K rows and
*> columns (i.e., B(1:K, 1:K) = 0 and B(K+1:N, K+1:N) upper triangular,
*> as produced by ZGGPRP).
*> It applies QR and RQ factorizations to sub-blocks of A and B to
*> deflate these leading K infinite eigenvalues.
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] COMPVL
*> \verbatim
*>          COMPVL is LOGICAL
*>          = .TRUE.:  Compute the left Schur vectors (VL).
*>          = .FALSE.: Do not compute the left Schur vectors.
*> \endverbatim
*>
*> \param[in] COMPVR
*> \verbatim
*>          COMPVR is LOGICAL
*>          = .TRUE.:  Compute the right Schur vectors (VR).
*>          = .FALSE.: Do not compute the right Schur vectors.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrices A, B, VL, and VR.
*>          N >= 0.
*> \endverbatim
*>
*> \param[in] K
*> \verbatim
*>          K is INTEGER
*>          The number of infinite eigenvalues to deflate (the block size).
*>          0 <= K <= N.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is COMPLEX*16 array, dimension (LDA, N)
*>          On entry, the matrix A corresponding to the preprocessed pencil (A, B).
*>          On exit, A has been updated by the unitary transformations.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>          The leading dimension of the array A.  LDA >= max(1,N).
*> \endverbatim
*>
*> \param[in,out] B
*> \verbatim
*>          B is COMPLEX*16 array, dimension (LDB, N)
*>          On entry, the singular upper triangular matrix B with B(1:K, 1:K) = 0.
*>          On exit, B has been updated by the unitary transformations.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>          The leading dimension of the array B.  LDB >= max(1,N).
*> \endverbatim
*>
*> \param[in,out] VL
*> \verbatim
*>          VL is COMPLEX*16 array, dimension (LDVL, N)
*>          If COMPVL = .TRUE., the left Schur vectors are accumulated in VL.
*> \endverbatim
*>
*> \param[in] LDVL
*> \verbatim
*>          LDVL is INTEGER
*>          The leading dimension of the array VL.
*>          If COMPVL = .TRUE., LDVL >= max(1,N).
*> \endverbatim
*>
*> \param[in,out] VR
*> \verbatim
*>          VR is COMPLEX*16 array, dimension (LDVR, N)
*>          If COMPVR = .TRUE., the right Schur vectors are accumulated in VR.
*> \endverbatim
*>
*> \param[in] LDVR
*> \verbatim
*>          LDVR is INTEGER
*>          The leading dimension of the array VR.
*>          If COMPVR = .TRUE., LDVR >= max(1,N).
*> \endverbatim
*>
*> \param[out] WORK
*> \verbatim
*>          WORK is COMPLEX*16 array, dimension (MAX(1,LWORK))
*>          On exit, if INFO = 0, WORK(1) returns the optimal LWORK.
*> \endverbatim
*>
*> \param[in] LWORK
*> \verbatim
*>          LWORK is INTEGER
*>          The dimension of the array WORK.
*>          LWORK >= max(1, 2*N).
*>          If LWORK = -1, then a workspace query is assumed;
*>          the routine
*>          only calculates the optimal size of the WORK array.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
      SUBROUTINE ZGGDEF( COMPVL, COMPVR, N, K, A, LDA, B, LDB,
     $                   VL, LDVL, VR, LDVR, WORK, LWORK, INFO )
      IMPLICIT NONE
*
*     Deflation of K infinite eigenvalues for ZGGEV4.
*
      LOGICAL            COMPVL, COMPVR
      INTEGER            N, K, LDA, LDB, LDVL, LDVR, LWORK, INFO
      COMPLEX*16         A( LDA, * ), B( LDB, * ), VL( LDVL, * ),
     $                   VR( LDVR, * ), WORK( * )
*
      COMPLEX*16         CZERO
      PARAMETER          ( CZERO = ( 0.0D0, 0.0D0 ) )
*
      INTEGER            I, J, REM
*
      EXTERNAL           ZGEQRF, ZUNMQR, ZGERQF, ZUNMRQ
*
      INFO = 0
      IF ( K .LE. 0 .OR. N .LE. 0 ) THEN
         RETURN
      END IF
*
      REM = N - K
*
*     QR portion (unpivoted) on A(:, 1:K)
      CALL ZGEQRF( N, K, A, LDA, WORK( 1 ), WORK( K + 1 ),
     $             LWORK - K, INFO )
      IF ( INFO .NE. 0 ) THEN
         RETURN
      END IF
*
      IF ( REM .GT. 0 ) THEN
         CALL ZUNMQR( 'L', 'C', N, REM, K, A, LDA, WORK( 1 ),
     $                A( 1, K + 1 ), LDA, WORK( K + 1 ),
     $                LWORK - K, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         CALL ZUNMQR( 'L', 'C', N, REM, K, A, LDA, WORK( 1 ),
     $                B( 1, K + 1 ), LDB, WORK( K + 1 ),
     $                LWORK - K, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
      IF ( COMPVL ) THEN
         CALL ZUNMQR( 'R', 'N', N, N, K, A, LDA, WORK( 1 ),
     $                VL, LDVL, WORK( K + 1 ), LWORK - K, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
*     RQ portion (unpivoted) on B(K+1:N, K+1:N)
      IF ( REM .GT. 0 ) THEN
         CALL ZGERQF( REM, REM, B( K + 1, K + 1 ), LDB, WORK( 1 ),
     $                WORK( REM + 1 ), LWORK - REM, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         CALL ZUNMRQ( 'R', 'C', N, REM, REM, B( K + 1, K + 1 ), LDB,
     $                WORK( 1 ), A( 1, K + 1 ), LDA, WORK( REM + 1 ),
     $                LWORK - REM, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         CALL ZUNMRQ( 'R', 'C', K, REM, REM, B( K + 1, K + 1 ), LDB,
     $                WORK( 1 ), B( 1, K + 1 ), LDB, WORK( REM + 1 ),
     $                LWORK - REM, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         IF ( COMPVR ) THEN
            CALL ZUNMRQ( 'R', 'C', N, REM, REM, B( K + 1, K + 1 ), LDB,
     $                   WORK( 1 ), VR( 1, K + 1 ), LDVR,
     $                   WORK( REM + 1 ), LWORK - REM, INFO )
            IF ( INFO .NE. 0 ) THEN
               RETURN
            END IF
         END IF
      END IF
*
      DO J = 1, MIN( K, N - 1 )
         DO I = J + 1, N
            A( I, J ) = CZERO
         END DO
      END DO
      DO J = K + 1, N - 1
         DO I = J + 1, N
            B( I, J ) = CZERO
         END DO
      END DO
*
      RETURN
      END
