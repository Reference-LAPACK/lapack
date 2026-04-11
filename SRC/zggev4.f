*> \brief \b ZGGEV4
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ZGGEV4 computes for a pair of N-by-N complex nonsymmetric matrices
*> (A,B) the generalized eigenvalues, and optionally, the left and/or
*> right generalized eigenvectors.
*>
*> This routine performs the following steps:
*> 1) Preprocessing (ZGGPRP)
*> 2) Deflation of infinite eigenvalues (ZGGDEF)
*> 3) Blocked Hessenberg-Triangular Reduction (ZGGHD4)
*> 4) QZ algorithm (ZLAQZ0)
*> 5) Eigenvector computation and normalization.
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
*> \param[in] JOBVL
*> \verbatim
*>          JOBVL is CHARACTER*1
*>          = 'N':  do not compute the left generalized eigenvectors;
*>          = 'V':  compute the left generalized eigenvectors.
*> \endverbatim
*>
*> \param[in] JOBVR
*> \verbatim
*>          JOBVR is CHARACTER*1
*>          = 'N':  do not compute the right generalized eigenvectors;
*>          = 'V':  compute the right generalized eigenvectors.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrices A, B, VL, and VR.
*>          N >= 0.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is COMPLEX*16 array, dimension (LDA, N)
*>          On entry, the matrix A.
*>          On exit, A has been overwritten.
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
*>          On entry, the matrix B.
*>          On exit, B has been overwritten.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>          The leading dimension of the array B.  LDB >= max(1,N).
*> \endverbatim
*>
*> \param[out] ALPHA
*> \verbatim
*>          ALPHA is COMPLEX*16 array, dimension (N)
*> \endverbatim
*>
*> \param[out] BETA
*> \verbatim
*>          BETA is COMPLEX*16 array, dimension (N)
*>          ALPHA(j)/BETA(j), j=1,...,N, will be the
*>          generalized eigenvalues.
*>          Deflated infinite eigenvalues will set BETA to zero.
*> \endverbatim
*>
*> \param[out] VL
*> \verbatim
*>          VL is COMPLEX*16 array, dimension (LDVL, N)
*>          If JOBVL = 'V', the left eigenvectors are stored here.
*> \endverbatim
*>
*> \param[in] LDVL
*> \verbatim
*>          LDVL is INTEGER
*>          The leading dimension of the array VL.
*>          LDVL >= 1, and if JOBVL = 'V', LDVL >= N.
*> \endverbatim
*>
*> \param[out] VR
*> \verbatim
*>          VR is COMPLEX*16 array, dimension (LDVR, N)
*>          If JOBVR = 'V', the right eigenvectors are stored here.
*> \endverbatim
*>
*> \param[in] LDVR
*> \verbatim
*>          LDVR is INTEGER
*>          The leading dimension of the array VR.
*>          LDVR >= 1, and if JOBVR = 'V', LDVR >= N.
*> \endverbatim
*>
*> \param[out] WORK
*> \verbatim
*>          WORK is COMPLEX*16 array, dimension (MAX(1,LWORK))
*>          On exit, if INFO = 0, WORK(1) returns the number of deflated
*>          infinite eigenvalues.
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
*>          RWORK is DOUBLE PRECISION array, dimension (MAX(1, 8*N))
*>          Workspace required for real magnitudes and operations.
*> \endverbatim
*>
*> \param[out] IWORK
*> \verbatim
*>          IWORK is INTEGER array, dimension (N)
*>          Pivot indices from preprocessing.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
      SUBROUTINE ZGGEV4( JOBVL, JOBVR, N, A, LDA, B, LDB, ALPHA, BETA,
     $                   VL, LDVL, VR, LDVR, WORK, LWORK, RWORK,
     $                   JPVT, INFO )
      IMPLICIT NONE
*
      CHARACTER          JOBVL, JOBVR
      INTEGER            N, LDA, LDB, LDVL, LDVR, LWORK, INFO
      INTEGER            JPVT( * )
      DOUBLE PRECISION   RWORK( * )
      COMPLEX*16   A( LDA, * ), B( LDB, * ), ALPHA( * ),
     $                   BETA( * ), VL( LDVL, * ), VR( LDVR, * ),
     $                   WORK( * )
*
      DOUBLE PRECISION   ZERO, ONE
      PARAMETER          ( ZERO = 0.0D0, ONE = 1.0D0 )
      COMPLEX*16   CZERO, CONE
      PARAMETER          ( CZERO = ( 0.0D0, 0.0D0 ),
     $                     CONE = ( 1.0D0, 0.0D0 ) )
*
      LOGICAL            COMPVL, COMPVR, ILASCL, ILBSCL, LDUM( 1 )
      CHARACTER          JOBQZ, JOBVEC, COMPQ, COMPZ
      INTEGER            WORKNEEDED, NINFINITE, IN, I, J, K, LDQRY,
     $                   ILO, IHI, ILEFT, IRIGHT, IRWRK
      DOUBLE PRECISION   TOL, EPS, SAFMIN, SMLNUM, BIGNUM,
     $                   ANRM, ANRMTO, BNRM, BNRMTO, TEMP
      COMPLEX*16   DUMMY( 1 ), X
*
      LOGICAL            LSAME
      DOUBLE PRECISION   ZLANGE, DLAMCH
      EXTERNAL           LSAME, ZLANGE, DLAMCH
      EXTERNAL           ZGGBAL, ZGGBAK, ZGGPRP, ZGGDEF,
     $                   ZGGHD4, ZGGHD3, ZGEQRF, ZUNMQR,
     $                   ZGERQF, ZUNMRQ, ZLAQZ0, ZTGEVC,
     $                   ZLASCL, ZLASET, XERBLA
*
      DOUBLE PRECISION   ABS1
      ABS1( X ) = ABS( DBLE( X ) ) + ABS( DIMAG( X ) )
*
      INFO = 0
      COMPVL = LSAME( JOBVL, 'V' )
      COMPVR = LSAME( JOBVR, 'V' )
*
      IF ( .NOT. COMPVL .AND. .NOT. LSAME( JOBVL, 'N' ) ) THEN
         INFO = -1
      ELSE IF ( .NOT. COMPVR .AND. .NOT. LSAME( JOBVR, 'N' ) ) THEN
         INFO = -2
      ELSE IF ( N .LT. 0 ) THEN
         INFO = -3
      ELSE IF ( LDA .LT. MAX( 1, N ) ) THEN
         INFO = -5
      ELSE IF ( LDB .LT. MAX( 1, N ) ) THEN
         INFO = -7
      ELSE IF ( LDVL .LT. 1 .OR. ( COMPVL .AND. LDVL .LT. N ) ) THEN
         INFO = -11
      ELSE IF ( LDVR .LT. 1 .OR. ( COMPVR .AND. LDVR .LT. N ) ) THEN
         INFO = -13
      END IF
      IF ( INFO .NE. 0 ) THEN
         CALL XERBLA( 'ZGGEV4', -INFO )
         RETURN
      END IF
*
      LDQRY = MAX( 1, N )
      IF ( COMPVL .OR. COMPVR ) THEN
         JOBQZ = 'S'
      ELSE
         JOBQZ = 'E'
      END IF
*
      IF ( COMPVL ) THEN
         COMPQ = 'V'
      ELSE
         COMPQ = 'N'
      END IF
      IF ( COMPVR ) THEN
         COMPZ = 'V'
      ELSE
         COMPZ = 'N'
      END IF
*
      IF ( COMPVL .AND. COMPVR ) THEN
         JOBVEC = 'B'
      ELSE IF ( COMPVL ) THEN
         JOBVEC = 'L'
      ELSE IF ( COMPVR ) THEN
         JOBVEC = 'R'
      ELSE
         JOBVEC = 'N'
      END IF
*
*     Workspace queries
      WORKNEEDED = 1
      IF ( N .GT. 0 ) THEN
         CALL ZGGPRP( COMPVL, COMPVR, N, A, LDA, B, LDB, VL, LDVL,
     $                VR, LDVR, DUMMY, -1, RWORK, JPVT, INFO )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZGGHD4( COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, DUMMY, -1, RWORK, INFO )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZGGHD3( COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZGEQRF( N, N, A, LDA, DUMMY, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED,
     $                     N + INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZUNMQR( 'L', 'C', N, N, N, A, LDA, DUMMY, DUMMY, LDQRY,
     $                DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED,
     $                     N + INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZGERQF( N, N, A, LDA, DUMMY, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED,
     $                     N + INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZUNMRQ( 'R', 'C', N, N, N, A, LDA, DUMMY, DUMMY, LDQRY,
     $                DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED,
     $                     N + INT( DBLE( DUMMY( 1 ) ) ) )
         CALL ZLAQZ0( JOBQZ, COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                ALPHA, BETA, VL, LDVL, VR, LDVR,
     $                DUMMY, -1, RWORK, 0, INFO )
         WORKNEEDED = MAX( WORKNEEDED, INT( DBLE( DUMMY( 1 ) ) ) )
         WORKNEEDED = MAX( WORKNEEDED, 2 * N )
      END IF
*
      IF ( LWORK .EQ. -1 ) THEN
         INFO = 0
         WORK( 1 ) = DCMPLX( DBLE( WORKNEEDED ), ZERO )
         RETURN
      END IF
*
      IF ( LWORK .LT. WORKNEEDED ) THEN
         INFO = -15
         CALL XERBLA( 'ZGGEV4', -INFO )
         RETURN
      END IF
*
      IF ( N .EQ. 0 ) THEN
         INFO = 0
         WORK( 1 ) = CZERO
         RETURN
      END IF
*
*     Step 0a: Scale A and B if max element is outside [SMLNUM, BIGNUM]
      EPS = DLAMCH( 'P' )
      SAFMIN = DLAMCH( 'S' )
      SMLNUM = SQRT( SAFMIN ) / EPS
      BIGNUM = ONE / SMLNUM
*
      ANRM = ZLANGE( 'M', N, N, A, LDA, RWORK )
      ANRMTO = ONE
      ILASCL = .FALSE.
      IF ( ( ANRM .GT. ZERO .AND. ANRM .LT. SMLNUM ) .OR.
     $     ANRM .GT. BIGNUM ) THEN
         ILASCL = .TRUE.
      END IF
      IF ( ILASCL ) THEN
         CALL ZLASCL( 'G', 0, 0, ANRM, ANRMTO, N, N, A, LDA, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
      BNRM = ZLANGE( 'M', N, N, B, LDB, RWORK )
      BNRMTO = ONE
      ILBSCL = .FALSE.
      IF ( ( BNRM .GT. ZERO .AND. BNRM .LT. SMLNUM ) .OR.
     $     BNRM .GT. BIGNUM ) THEN
         ILBSCL = .TRUE.
      END IF
      IF ( ILBSCL ) THEN
         CALL ZLASCL( 'G', 0, 0, BNRM, BNRMTO, N, N, B, LDB, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
*     Step 0b: Permute A and B to isolate eigenvalues if possible
      ILEFT = 1
      IRIGHT = N + 1
      IRWRK = IRIGHT + N
      CALL ZGGBAL( 'P', N, A, LDA, B, LDB, ILO, IHI, RWORK( ILEFT ),
     $             RWORK( IRIGHT ), RWORK( IRWRK ), INFO )
      IF ( INFO .NE. 0 ) THEN
         RETURN
      END IF
*
      NINFINITE = 0
      IF ( ILO .EQ. IHI ) THEN
*        Already triangular after permutation
         IF ( COMPVL ) THEN
            CALL ZLASET( 'F', N, N, CZERO, CONE, VL, LDVL )
         END IF
         IF ( COMPVR ) THEN
            CALL ZLASET( 'F', N, N, CZERO, CONE, VR, LDVR )
         END IF
         DO I = 1, N
            TEMP = ABS( B( I, I ) )
            IF ( TEMP .GT. ZERO ) THEN
               X = DCONJG( B( I, I ) ) / TEMP
               DO J = I, N
                  A( I, J ) = X * A( I, J )
                  B( I, J ) = X * B( I, J )
               END DO
               B( I, I ) = DCMPLX( TEMP, ZERO )
               IF ( COMPVL ) THEN
                  VL( I, I ) = DCONJG( X )
               END IF
            END IF
            ALPHA( I ) = A( I, I )
            BETA( I ) = B( I, I )
         END DO
      ELSE
*        Step 1: Preprocessing
         CALL ZGGPRP( COMPVL, COMPVR, N, A, LDA, B, LDB, VL, LDVL,
     $                VR, LDVR, WORK, LWORK, RWORK( IRWRK ), JPVT,
     $                INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         TOL = DBLE( WORK( 2 ) )
         DO K = 1, N
            IF ( TOL .LT. ABS( B( K, K ) ) ) EXIT
            NINFINITE = NINFINITE + 1
            DO I = 1, NINFINITE
               B( I, K ) = CZERO
            END DO
         END DO
*
*        Step 2: Deflation
         IF ( NINFINITE .GT. 0 ) THEN
            CALL ZGGDEF( COMPVL, COMPVR, N, NINFINITE, A, LDA, B, LDB,
     $                   VL, LDVL, VR, LDVR, WORK, LWORK, INFO )
            IF ( INFO .NE. 0 ) THEN
               RETURN
            END IF
         END IF
*
         DO I = 1, NINFINITE
            ALPHA( I ) = A( I, I )
            BETA( I ) = CZERO
         END DO
*
*        Add small perturbation to B if needed
         DO I = NINFINITE + 1, N
            IF ( TOL .GE. ABS( B( I, I ) ) ) THEN
               B( I, I ) = DCMPLX( TOL, ZERO )
            END IF
         END DO
*
*        Step 3: Hessenberg-Triangular Reduction (with ZGGHD3 fallback)
         CALL ZGGHD4( COMPQ, COMPZ, N, NINFINITE + 1, N, A, LDA,
     $                B, LDB, VL, LDVL, VR, LDVR, WORK, LWORK,
     $                RWORK( IRWRK ), INFO )
         IF ( INFO .GT. 0 ) THEN
            K = INFO
            CALL ZGGHD3( COMPQ, COMPZ, N, K, N, A, LDA, B, LDB,
     $                   VL, LDVL, VR, LDVR, WORK, LWORK, INFO )
         END IF
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
*
*        Step 4: QZ
         IF ( NINFINITE .NE. N ) THEN
            CALL ZLAQZ0( JOBQZ, COMPQ, COMPZ, N, NINFINITE + 1, N,
     $                   A, LDA, B, LDB, ALPHA, BETA, VL, LDVL, VR,
     $                   LDVR, WORK, LWORK, RWORK( IRWRK ), 0, INFO )
            IF ( INFO .NE. 0 ) THEN
               RETURN
            END IF
         END IF
      END IF
*
*     Step 5: Eigenvectors (unblocked ZTGEVC)
      IF ( COMPVL .OR. COMPVR ) THEN
         LDUM( 1 ) = .FALSE.
         CALL ZTGEVC( JOBVEC, 'B', LDUM, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, N, IN, WORK, RWORK( IRWRK ),
     $                INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
*     Undo permutation balancing and normalize left eigenvectors
      IF ( COMPVL ) THEN
         CALL ZGGBAK( 'P', 'L', N, ILO, IHI, RWORK( ILEFT ),
     $                RWORK( IRIGHT ), N, VL, LDVL, INFO )
         DO I = 1, N
            TEMP = ZERO
            DO J = 1, N
               TEMP = MAX( TEMP, ABS1( VL( J, I ) ) )
            END DO
            IF ( TEMP .GT. ZERO ) THEN
               TEMP = ONE / TEMP
               DO J = 1, N
                  VL( J, I ) = VL( J, I ) * DCMPLX( TEMP, ZERO )
               END DO
            END IF
         END DO
      END IF
*
*     Undo permutation balancing and normalize right eigenvectors
      IF ( COMPVR ) THEN
         CALL ZGGBAK( 'P', 'R', N, ILO, IHI, RWORK( ILEFT ),
     $                RWORK( IRIGHT ), N, VR, LDVR, INFO )
         DO I = 1, N
            TEMP = ZERO
            DO J = 1, N
               TEMP = MAX( TEMP, ABS1( VR( J, I ) ) )
            END DO
            IF ( TEMP .GT. ZERO ) THEN
               TEMP = ONE / TEMP
               DO J = 1, N
                  VR( J, I ) = VR( J, I ) * DCMPLX( TEMP, ZERO )
               END DO
            END IF
         END DO
      END IF
*
*     Undo scaling if necessary
      IF ( ILASCL ) THEN
         CALL ZLASCL( 'G', 0, 0, ANRMTO, ANRM, N, 1, ALPHA, N, INFO )
      END IF
      IF ( ILBSCL ) THEN
         CALL ZLASCL( 'G', 0, 0, BNRMTO, BNRM, N, 1, BETA, N, INFO )
      END IF
*
      WORK( 1 ) = DCMPLX( DBLE( NINFINITE ), ZERO )
*
      RETURN
      END
