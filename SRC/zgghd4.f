*> \brief \b ZGGHD4
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ZGGHD4 reduces a pair of complex matrices (A,B) to generalized upper
*> Hessenberg form using unitary transformations, where A is a
*> general matrix and B is upper triangular. This routine employs the
*> iterative Hessenberg-triangular reduction algorithm (IterHT) of
*> Steel and Vandebril.
*>
*> Ref: T. Steel, R. Vandebril, "A novel, blocked algorithm for the
*>      reduction to Hessenberg-triangular form", Electronic Journal of
*>      Linear Algebra, Vol. 38 (2022), pp. 712--728.
*>      https://doi.org/10.13001/ela.2022.6483
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] COMPQ
*> \verbatim
*>          COMPQ is CHARACTER*1
*>          = 'N': do not compute Q;
*>          = 'I': Q is initialized to the unit matrix, and the
*>                 unitary matrix Q is returned;
*>          = 'V': Q must contain a unitary matrix Q1 on entry,
*>                 and the product Q1*Q is returned.
*> \endverbatim
*>
*> \param[in] COMPZ
*> \verbatim
*>          COMPZ is CHARACTER*1
*>          = 'N': do not compute Z;
*>          = 'I': Z is initialized to the unit matrix, and the
*>                 unitary matrix Z is returned;
*>          = 'V': Z must contain a unitary matrix Z1 on entry,
*>                 and the product Z1*Z is returned.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrices A and B.  N >= 0.
*> \endverbatim
*>
*> \param[in] ILO
*> \param[in] IHI
*> \verbatim
*>          ILO and IHI are INTEGER
*>          It is assumed that A is already upper triangular in rows
*>          and columns 1:ILO-1 and IHI+1:N. ILO and IHI are normally
*>          set by a previous call to ZGGBAL.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is COMPLEX*16 array, dimension (LDA, N)
*>          On entry, the N-by-N general matrix to be reduced.
*>          On exit, the upper triangle and the first subdiagonal of A
*>          are overwritten with the upper Hessenberg matrix H.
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
*>          On entry, the N-by-N upper triangular matrix B.
*>          On exit, the upper triangular matrix T = Q**H B Z.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>          The leading dimension of the array B.  LDB >= max(1,N).
*> \endverbatim
*>
*> \param[in,out] Q
*> \verbatim
*>          Q is COMPLEX*16 array, dimension (LDQ, N)
*>          If COMPQ='N', then Q is not referenced.
*>          If COMPQ='V', on entry Q must contain a unitary matrix.
*>          If COMPQ='I', on exit Q contains the unitary matrix.
*> \endverbatim
*>
*> \param[in] LDQ
*> \verbatim
*>          LDQ is INTEGER
*>          The leading dimension of the array Q.
*>          LDQ >= N if COMPQ='V' or 'I'; LDQ >= 1 otherwise.
*> \endverbatim
*>
*> \param[in,out] Z
*> \verbatim
*>          Z is COMPLEX*16 array, dimension (LDZ, N)
*>          If COMPZ='N', then Z is not referenced.
*>          If COMPZ='V', on entry Z must contain a unitary matrix.
*>          If COMPZ='I', on exit Z contains the unitary matrix.
*> \endverbatim
*>
*> \param[in] LDZ
*> \verbatim
*>          LDZ is INTEGER
*>          The leading dimension of the array Z.
*>          LDZ >= N if COMPZ='V' or 'I'; LDZ >= 1 otherwise.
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
*>          If LWORK = -1, then a workspace query is assumed.
*>          Note that this routine requires O(N**2) workspace
*>          (at least N*(N+1) plus the workspace required by the
*>          internal Hessenberg and RQ routines).
*> \endverbatim
*>
*> \param[out] RWORK
*> \verbatim
*>          RWORK is DOUBLE PRECISION array, dimension (N)
*>          Workspace array used for computing matrix norms.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*>          > 0:  if INFO = K, the iterative algorithm did not converge
*>                within 10 iterations; columns ILO:K-1 have been reduced
*>                to upper Hessenberg form and B remains upper triangular.
*> \endverbatim
      SUBROUTINE ZGGHD4( COMPQ, COMPZ, N, ILO, IHI, A, LDA, B, LDB,
     $                   Q, LDQ, Z, LDZ, WORK, LWORK, RWORK, INFO )
      IMPLICIT NONE
*
*     Hessenberg-Triangular reduction of (A, B) in rows/cols ILO:IHI
*     (1-indexed inclusive) using the IterHT method (Steel & Vandebril, 2022).
*
      CHARACTER          COMPQ, COMPZ
      INTEGER            N, ILO, IHI, LDA, LDB, LDQ, LDZ, LWORK, INFO
      DOUBLE PRECISION   RWORK( * )
      COMPLEX*16         A( LDA, * ), B( LDB, * ), Q( LDQ, * ),
     $                   Z( LDZ, * ), WORK( * )
*
      INTEGER            COMP_NONE, COMP_INIT, COMP_UPDATE, MAX_ITERS
      PARAMETER          ( COMP_NONE = 0, COMP_INIT = 1,
     $                     COMP_UPDATE = 2, MAX_ITERS = 10 )
      DOUBLE PRECISION   ZERO
      PARAMETER          ( ZERO = 0.0D0 )
      COMPLEX*16         CZERO, CONE
      PARAMETER          ( CZERO = ( 0.0D0, 0.0D0 ),
     $                     CONE = ( 1.0D0, 0.0D0 ) )
*
      INTEGER            WORKNEEDED, IERR, NITER, NCOLS, JOBQ, JOBZ
      INTEGER            I, J, K, LDQRY, IW, LW
      DOUBLE PRECISION   NORMA, TOL, NORM, EPS
      COMPLEX*16         DUMMY( 1 )
*
      LOGICAL            LSAME
      DOUBLE PRECISION   ZLANGE, DLAMCH
      EXTERNAL           LSAME, ZLANGE, DLAMCH
      EXTERNAL           ZGEHRD, ZUNMHR, ZGERQF, ZUNMRQ, ZTRSM, ZLACPY
*
      INFO = 0
*
      IF ( LSAME( COMPQ, 'I' ) ) THEN
         JOBQ = COMP_INIT
      ELSE IF ( LSAME( COMPQ, 'V' ) ) THEN
         JOBQ = COMP_UPDATE
      ELSE
         JOBQ = COMP_NONE
      END IF
*
      IF ( LSAME( COMPZ, 'I' ) ) THEN
         JOBZ = COMP_INIT
      ELSE IF ( LSAME( COMPZ, 'V' ) ) THEN
         JOBZ = COMP_UPDATE
      ELSE
         JOBZ = COMP_NONE
      END IF
*
      LDQRY = MAX( 1, N )
      WORKNEEDED = 2 * ( N + 1 )
      IF ( N .GT. 0 ) THEN
         CALL ZGEHRD( N, 1, N, DUMMY, LDQRY, DUMMY, DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZUNMHR( 'L', 'C', N, N, 1, N, DUMMY, LDQRY, DUMMY,
     $                DUMMY, LDQRY, DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         IF ( JOBQ .NE. COMP_NONE ) THEN
            CALL ZUNMHR( 'R', 'N', N, N, 1, N, DUMMY, LDQRY, DUMMY,
     $                   DUMMY, LDQRY, DUMMY, -1, IERR )
            WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         END IF
         CALL ZGERQF( N, N, DUMMY, LDQRY, DUMMY, DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZUNMRQ( 'R', 'C', N, N, N, DUMMY, LDQRY, DUMMY,
     $                DUMMY, LDQRY, DUMMY, -1, IERR )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         WORKNEEDED = WORKNEEDED + N * ( N + 1 )
      END IF
*
      IF ( LWORK .EQ. -1 ) THEN
         WORK( 1 ) = DCMPLX( DBLE( WORKNEEDED ), ZERO )
         INFO = 0
         RETURN
      END IF
*
      IF ( LWORK .LT. WORKNEEDED ) THEN
         INFO = -15
         RETURN
      END IF
*
      IF ( JOBQ .EQ. COMP_INIT ) THEN
         DO J = 1, N
            DO I = 1, N
               Q( I, J ) = CZERO
            END DO
            Q( J, J ) = CONE
         END DO
      END IF
      IF ( JOBZ .EQ. COMP_INIT ) THEN
         DO J = 1, N
            DO I = 1, N
               Z( I, J ) = CZERO
            END DO
            Z( J, J ) = CONE
         END DO
      END IF
*
      IF ( IHI - ILO .LE. 1 ) THEN
         RETURN
      END IF
*
      IW = N * N + 1
      LW = LWORK - N * N
*
      EPS = DLAMCH( 'P' )
      NORMA = ZLANGE( 'F', N, N, A, LDA, RWORK )
      TOL = EPS * NORMA
      NITER = 0
      K = ILO
*
*     Skip columns that are already in upper Hessenberg form
      DO WHILE ( K .LE. IHI - 2 )
         NORM = ZERO
         DO I = K + 2, IHI
            NORM = MAX( NORM, ABS( A( I, K ) ) )
         END DO
         IF ( NORM .GT. TOL ) EXIT
         DO I = K + 2, IHI
            A( I, K ) = CZERO
         END DO
         K = K + 1
      END DO
*
      DO WHILE ( K .LE. IHI - 2 )
         NITER = NITER + 1
         NCOLS = IHI - K + 1
*
*        Copy A(K:IHI, K:IHI) into X = WORK(1:NCOLS*NCOLS)
         CALL ZLACPY( 'A', NCOLS, NCOLS, A( K, K ), LDA,
     $                WORK( 1 ), NCOLS )
*
*        X = X * B(K:IHI, K:IHI)^{-1}
         CALL ZTRSM( 'R', 'U', 'N', 'N', NCOLS, NCOLS, CONE,
     $               B( K, K ), LDB, WORK( 1 ), NCOLS )
*
*        Hessenberg reduction of X: X = Qc * H * Qc**H
         CALL ZGEHRD( NCOLS, 1, NCOLS, WORK( 1 ), NCOLS, WORK( IW ),
     $                WORK( IW + NCOLS ), LW - NCOLS, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
*
*        A(K:IHI, K:IHI) = Qc^H * A(K:IHI, K:IHI)
         CALL ZUNMHR( 'L', 'C', NCOLS, NCOLS, 1, NCOLS, WORK( 1 ),
     $                NCOLS, WORK( IW ), A( K, K ), LDA,
     $                WORK( IW + NCOLS ), LW - NCOLS, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
*
*        B(K:IHI, K:IHI) = Qc^H * B(K:IHI, K:IHI)
         CALL ZUNMHR( 'L', 'C', NCOLS, NCOLS, 1, NCOLS, WORK( 1 ),
     $                NCOLS, WORK( IW ), B( K, K ), LDB,
     $                WORK( IW + NCOLS ), LW - NCOLS, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
*
         IF ( JOBQ .NE. COMP_NONE ) THEN
            CALL ZUNMHR( 'R', 'N', N, NCOLS, 1, NCOLS, WORK( 1 ),
     $                   NCOLS, WORK( IW ), Q( 1, K ), LDQ,
     $                   WORK( IW + NCOLS ), LW - NCOLS, IERR )
            IF ( IERR .NE. 0 ) THEN
               INFO = IERR
               RETURN
            END IF
         END IF
*
*        RQ factorization of B(K:IHI, K:IHI)
         CALL ZGERQF( NCOLS, NCOLS, B( K, K ), LDB, WORK( IW ),
     $                WORK( IW + NCOLS ), LW - NCOLS, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
*
*        A(1:IHI, K:IHI) = A(1:IHI, K:IHI) * Zc^H
         CALL ZUNMRQ( 'R', 'C', IHI, NCOLS, NCOLS, B( K, K ), LDB,
     $                WORK( IW ), A( 1, K ), LDA,
     $                WORK( IW + NCOLS ), LW - NCOLS, IERR )
         IF ( IERR .NE. 0 ) THEN
            INFO = IERR
            RETURN
         END IF
*
*        B(1:K-1, K:IHI) = B(1:K-1, K:IHI) * Zc^H
         IF ( K .GT. 1 ) THEN
            CALL ZUNMRQ( 'R', 'C', K - 1, NCOLS, NCOLS, B( K, K ),
     $                   LDB, WORK( IW ), B( 1, K ), LDB,
     $                   WORK( IW + NCOLS ), LW - NCOLS, IERR )
            IF ( IERR .NE. 0 ) THEN
               INFO = IERR
               RETURN
            END IF
         END IF
*
         IF ( JOBZ .NE. COMP_NONE ) THEN
            CALL ZUNMRQ( 'R', 'C', N, NCOLS, NCOLS, B( K, K ), LDB,
     $                   WORK( IW ), Z( 1, K ), LDZ,
     $                   WORK( IW + NCOLS ), LW - NCOLS, IERR )
            IF ( IERR .NE. 0 ) THEN
               INFO = IERR
               RETURN
            END IF
         END IF
*
*        Zero strictly lower triangular part of B(K:IHI, K:IHI)
         DO J = K, IHI - 1
            DO I = J + 1, IHI
               B( I, J ) = CZERO
            END DO
         END DO
*
*        Advance K while sub-subdiagonal entries of column K are <= TOL
         DO WHILE ( K .LE. IHI - 2 )
            NORM = ZERO
            DO I = K + 2, IHI
               NORM = MAX( NORM, ABS( A( I, K ) ) )
            END DO
            IF ( NORM .GT. TOL ) EXIT
            DO I = K + 2, IHI
               A( I, K ) = CZERO
            END DO
            K = K + 1
         END DO
*
         IF ( NITER .EQ. MAX_ITERS .AND. K .LE. IHI - 2 ) THEN
            INFO = K
            RETURN
         END IF
      END DO
*
      RETURN
      END
