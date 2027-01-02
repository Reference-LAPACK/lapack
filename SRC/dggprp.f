*> \brief \b DGGPRP
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> DGGPRP is a preprocessing routine for the generalized eigenvalue
*> problem (A, B). It computes a Rank-Revealing RQ (RRRQ) factorization
*> of B to isolate infinite eigenvalues at the leading diagonal entries
*> of B. Because LAPACK does not provide an RRRQ routine directly, the
*> factorization is computed via transposes, row/column reversals,
*> and LAPACK's Rank-Revealing QR routine (DGEQP3). The
*> corresponding orthogonal transformations are applied to A and
*> optionally accumulated in Q and Z.
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] WANTQ
*> \verbatim
*>          WANTQ is LOGICAL
*>          = .TRUE.:  Initialize and compute the orthogonal matrix Q.
*>          = .FALSE.: Do not compute Q.
*> \endverbatim
*>
*> \param[in] WANTZ
*> \verbatim
*>          WANTZ is LOGICAL
*>          = .TRUE.:  Initialize and compute the orthogonal matrix Z.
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
*>          A is DOUBLE PRECISION array, dimension (LDA, N)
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
*>          B is DOUBLE PRECISION array, dimension (LDB, N)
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
*>          Q is DOUBLE PRECISION array, dimension (LDQ, N)
*>          If WANTQ = .TRUE., contains the initialized orthogonal matrix.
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
*>          Z is DOUBLE PRECISION array, dimension (LDZ, N)
*>          If WANTZ = .TRUE., contains the initialized orthogonal matrix.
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
*>          WORK is DOUBLE PRECISION array, dimension (MAX(1,LWORK))
*>          On exit, if INFO = 0, WORK(1) returns the norm of B, and
*>          WORK(2) returns the tolerance computed.
*> \endverbatim
*>
*> \param[in] LWORK
*> \verbatim
*>          LWORK is INTEGER
*>          The dimension of the array WORK.
*>          If LWORK = -1, then a workspace query is assumed.
*> \endverbatim
*>
*> \param[out] JPVT
*> \verbatim
*>          JPVT is INTEGER array, dimension (N)
*>          On exit, contains the pivot indices from DGEQP3.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
      SUBROUTINE DGGPRP( WANTQ, WANTZ, N, A, LDA, B, LDB, Q, LDQ,
     $                   Z, LDZ, WORK, LWORK, JPVT, INFO )
      IMPLICIT NONE
*
*     RRRQ preprocessing step for DGGEV4.
*
      LOGICAL            WANTQ, WANTZ
      INTEGER            N, LDA, LDB, LDQ, LDZ, LWORK, INFO
      INTEGER            JPVT( * )
      DOUBLE PRECISION   A( LDA, * ), B( LDB, * ), Q( LDQ, * ),
     $                   Z( LDZ, * ), WORK( * )
*
      DOUBLE PRECISION   ZERO, ONE
      PARAMETER          ( ZERO = 0.0D0, ONE = 1.0D0 )
*
      INTEGER            I, J, IERR, WORKNEEDED
      DOUBLE PRECISION   NORMB, TOL, DUMMY( 1 )
*
      DOUBLE PRECISION   DLANGE, DLAMCH
      EXTERNAL           DLANGE, DLAMCH
      EXTERNAL           DGEQP3, DORMQR, DORGQR, DLAPMR, DLATRN, DLAREV
*
      INFO = 0
      WORKNEEDED = 0
      IF ( N .GT. 0 ) THEN
         CALL DGEQP3( N, N, B, LDB, JPVT, DUMMY, DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DUMMY( 1 ) ) )
         CALL DORMQR( 'R', 'N', N, N, N, B, LDB, DUMMY, A, LDA,
     $                DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DUMMY( 1 ) ) )
         IF ( WANTZ ) THEN
            CALL DORGQR( N, N, N, Z, LDZ, DUMMY, DUMMY, -1, IERR )
            WORKNEEDED = MAX( WORKNEEDED, INT( DUMMY( 1 ) ) )
         END IF
         WORKNEEDED = WORKNEEDED + N
      END IF
      WORKNEEDED = MAX( WORKNEEDED, 2 )
*
      IF ( LWORK .EQ. -1 ) THEN
         WORK( 1 ) = DBLE( WORKNEEDED )
         INFO = 0
         RETURN
      END IF
      IF ( LWORK .LT. WORKNEEDED ) THEN
         INFO = -13
         RETURN
      END IF
      IF ( N .EQ. 0 ) THEN
         WORK( 1 ) = ZERO
         WORK( 2 ) = ZERO
         RETURN
      END IF
*
      NORMB = DLANGE( 'F', N, N, B, LDB, WORK )
      TOL = NORMB * DLAMCH( 'P' )
*
*     Transpose B in-place: B := B**T
      CALL DLATRN( N, B, LDB )
*
*     Reverse the order of the columns of B
      CALL DLAREV( 'C', N, B, LDB )
*
*     Compute column-pivoted QR factorization of B (DGEQP3)
      DO I = 1, N
         JPVT( I ) = 0
      END DO
      CALL DGEQP3( N, N, B, LDB, JPVT, WORK( 1 ), WORK( N + 1 ),
     $             LWORK - N, IERR )
      IF ( IERR .NE. 0 ) THEN
         INFO = IERR
         RETURN
      END IF
*
*     Reverse the order of the rows of A
      CALL DLAREV( 'R', N, A, LDA )
*     Permute the rows of A according to JPVT
      CALL DLAPMR( .TRUE., N, N, A, LDA, JPVT )
*     Post-multiply A by the orthogonal factor Q from QR
      CALL DORMQR( 'R', 'N', N, N, N, B, LDB, WORK( 1 ), A, LDA,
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
               Q( I, J ) = ZERO
            END DO
         END DO
         DO J = 1, N
            I = N - JPVT( N - J + 1 ) + 1
            Q( I, J ) = ONE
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
         CALL DORGQR( N, N, N, Z, LDZ, WORK( 1 ), WORK( N + 1 ),
     $                LWORK - N, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
         CALL DLAREV( 'C', N, Z, LDZ )
      END IF
*
*     Reverse the order of both rows and columns of A
      CALL DLAREV( 'B', N, A, LDA )
*
*     Zero strictly lower triangle of B, transpose, and reverse rows/columns
      DO J = 1, N - 1
         DO I = J + 1, N
            B( I, J ) = ZERO
         END DO
      END DO
      CALL DLATRN( N, B, LDB )
      CALL DLAREV( 'B', N, B, LDB )
*
      WORK( 1 ) = NORMB
      WORK( 2 ) = TOL
*
      RETURN
      END
