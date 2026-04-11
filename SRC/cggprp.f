*> \brief \b CGGPRP
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> CGGPRP is a preprocessing routine for the generalized eigenvalue
*> problem (A, B). It computes a Rank-Revealing RQ (RRRQ) factorization
*> of B to isolate infinite eigenvalues at the leading diagonal entries
*> of B. Because LAPACK does not provide an RRRQ routine directly, the
*> factorization is computed via conjugate transposes, row/column reversals,
*> and LAPACK's Rank-Revealing QR routine (CGEQP3). The
*> corresponding unitary transformations are applied to A and
*> optionally accumulated in Q and Z.
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] WANTQ
*> \verbatim
*>          WANTQ is LOGICAL
*>          = .TRUE.:  Initialize and compute the unitary matrix Q.
*>          = .FALSE.: Do not compute Q.
*> \endverbatim
*>
*> \param[in] WANTZ
*> \verbatim
*>          WANTZ is LOGICAL
*>          = .TRUE.:  Initialize and compute the unitary matrix Z.
*>          = .FALSE.: Do not compute Z.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrices A and B.  N >= 0.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is COMPLEX array, dimension (LDA, N)
*>          On entry, the matrix A.
*>          On exit, A is overwritten by the preprocessed matrix.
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
*>          B is COMPLEX array, dimension (LDB, N)
*>          On entry, the matrix B.
*>          On exit, B is overwritten by the preprocessed upper
*>          triangular matrix from the RRRQ factorization.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>          The leading dimension of the array B.  LDB >= max(1,N).
*> \endverbatim
*>
*> \param[out] Q
*> \verbatim
*>          Q is COMPLEX array, dimension (LDQ, N)
*>          If WANTQ = .TRUE., contains the initialized unitary matrix.
*> \endverbatim
*>
*> \param[in] LDQ
*> \verbatim
*>          LDQ is INTEGER
*>          The leading dimension of the array Q.
*>          If WANTQ = .TRUE., LDQ >= max(1,N).
*> \endverbatim
*>
*> \param[out] Z
*> \verbatim
*>          Z is COMPLEX array, dimension (LDZ, N)
*>          If WANTZ = .TRUE., contains the initialized unitary matrix.
*> \endverbatim
*>
*> \param[in] LDZ
*> \verbatim
*>          LDZ is INTEGER
*>          The leading dimension of the array Z.
*>          If WANTZ = .TRUE., LDZ >= max(1,N).
*> \endverbatim
*>
*> \param[out] WORK
*> \verbatim
*>          WORK is COMPLEX array, dimension (MAX(1,LWORK))
*>          On exit, if INFO = 0 and LWORK = -1, WORK(1) returns the optimal
*>          LWORK. On normal exit, REAL(WORK(1)) returns the Frobenius norm
*>          of B and REAL(WORK(2)) returns the rank tolerance.
*> \endverbatim
*>
*> \param[in] LWORK
*> \verbatim
*>          LWORK is INTEGER
*>          The dimension of the array WORK.
*>          If LWORK = -1, then a workspace query is assumed.
*> \endverbatim
*>
*> \param[out] RWORK
*> \verbatim
*>          RWORK is REAL array, dimension (MAX(1, 2*N))
*>          Workspace array used by CGEQP3.
*> \endverbatim
*>
*> \param[out] JPVT
*> \verbatim
*>          JPVT is INTEGER array, dimension (N)
*>          On exit, contains the pivot indices from CGEQP3.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
      SUBROUTINE CGGPRP( WANTQ, WANTZ, N, A, LDA, B, LDB, Q, LDQ,
     $                   Z, LDZ, WORK, LWORK, RWORK, JPVT, INFO )
      IMPLICIT NONE
*
*     RRRQ preprocessing step for CGGEV4.
*
      LOGICAL            WANTQ, WANTZ
      INTEGER            N, LDA, LDB, LDQ, LDZ, LWORK, INFO
      INTEGER            JPVT( * )
      REAL               RWORK( * )
      COMPLEX            A( LDA, * ), B( LDB, * ), Q( LDQ, * ),
     $                   Z( LDZ, * ), WORK( * )
*
      REAL               ZERO
      PARAMETER          ( ZERO = 0.0E0 )
      COMPLEX            CZERO, CONE
      PARAMETER          ( CZERO = ( 0.0E0, 0.0E0 ),
     $                     CONE = ( 1.0E0, 0.0E0 ) )
*
      INTEGER            I, J, IERR, WORKNEEDED
      REAL               NORMB, TOL
      COMPLEX            DUMMY( 1 )
*
      REAL               CLANGE, SLAMCH
      EXTERNAL           CLANGE, SLAMCH
      EXTERNAL           CGEQP3, CUNMQR, CUNGQR, CLAPMR, CLATRN, CLAREV
*
      INFO = 0
      WORKNEEDED = 0
      IF ( N .GT. 0 ) THEN
         CALL CGEQP3( N, N, B, LDB, JPVT, DUMMY, DUMMY, -1, RWORK,
     $                IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( REAL( DUMMY( 1 ) ) ) )
         CALL CUNMQR( 'R', 'N', N, N, N, B, LDB, DUMMY, A, LDA,
     $                DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( REAL( DUMMY( 1 ) ) ) )
         IF ( WANTZ ) THEN
            CALL CUNGQR( N, N, N, Z, LDZ, DUMMY, DUMMY, -1, IERR )
            WORKNEEDED = MAX( WORKNEEDED, INT( REAL( DUMMY( 1 ) ) ) )
         END IF
         WORKNEEDED = WORKNEEDED + N
      END IF
      WORKNEEDED = MAX( WORKNEEDED, 2 )
*
      IF ( LWORK .EQ. -1 ) THEN
         WORK( 1 ) = CMPLX( REAL( WORKNEEDED ), ZERO )
         INFO = 0
         RETURN
      END IF
      IF ( LWORK .LT. WORKNEEDED ) THEN
         INFO = -13
         RETURN
      END IF
      IF ( N .EQ. 0 ) THEN
         WORK( 1 ) = CZERO
         WORK( 2 ) = CZERO
         RETURN
      END IF
*
      NORMB = CLANGE( 'F', N, N, B, LDB, RWORK )
      TOL = NORMB * SLAMCH( 'P' )
*
*     Conjugate-transpose B in-place: B := B**H
      CALL CLATRN( N, B, LDB )
*
*     Reverse the order of the columns of B
      CALL CLAREV( 'C', N, B, LDB )
*
*     Compute column-pivoted QR factorization of B (CGEQP3)
      DO I = 1, N
         JPVT( I ) = 0
      END DO
      CALL CGEQP3( N, N, B, LDB, JPVT, WORK( 1 ), WORK( N + 1 ),
     $             LWORK - N, RWORK, IERR )
      IF ( IERR .NE. 0 ) THEN
         INFO = IERR
         RETURN
      END IF
*
*     Reverse the order of the rows of A
      CALL CLAREV( 'R', N, A, LDA )
*     Permute the rows of A according to JPVT
      CALL CLAPMR( .TRUE., N, N, A, LDA, JPVT )
*     Post-multiply A by the unitary factor Q from QR
      CALL CUNMQR( 'R', 'N', N, N, N, B, LDB, WORK( 1 ), A, LDA,
     $             WORK( N + 1 ), LWORK - N, IERR )
      IF ( IERR .NE. 0 ) THEN
         INFO = IERR
         RETURN
      END IF
*
      IF ( WANTQ ) THEN
*        Initialize Q = J * P * J
         DO J = 1, N
            DO I = 1, N
               Q( I, J ) = CZERO
            END DO
         END DO
         DO J = 1, N
            I = N - JPVT( N - J + 1 ) + 1
            Q( I, J ) = CONE
         END DO
      END IF
*
      IF ( WANTZ ) THEN
*        Copy B into Z
         DO J = 1, N
            DO I = 1, N
               Z( I, J ) = B( I, J )
            END DO
         END DO
         CALL CUNGQR( N, N, N, Z, LDZ, WORK( 1 ), WORK( N + 1 ),
     $                LWORK - N, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
         CALL CLAREV( 'C', N, Z, LDZ )
      END IF
*
*     Reverse the order of both rows and columns of A
      CALL CLAREV( 'B', N, A, LDA )
*
*     Zero strictly lower triangle of B, conjugate transpose, and reverse rows/columns
      DO J = 1, N - 1
         DO I = J + 1, N
            B( I, J ) = CZERO
         END DO
      END DO
      CALL CLATRN( N, B, LDB )
      CALL CLAREV( 'B', N, B, LDB )
*
      WORK( 1 ) = CMPLX( NORMB, ZERO )
      WORK( 2 ) = CMPLX( TOL, ZERO )
*
      RETURN
      END
