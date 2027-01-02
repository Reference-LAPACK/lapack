*> \brief \b DGGEV4
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> DGGEV4 computes for a pair of N-by-N real nonsymmetric matrices (A,B)
*> the generalized eigenvalues, and optionally, the left and/or right
*> generalized eigenvectors.
*>
*> This routine performs the following steps:
*> 1) Preprocessing (DGGPRP)
*> 2) Deflation of infinite eigenvalues (DGGDEF)
*> 3) Blocked Hessenberg-Triangular Reduction (DGGHD4)
*> 4) QZ algorithm (DLAQZ0)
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
*>          The order of the matrices A, B, VL, and VR.  N >= 0.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is DOUBLE PRECISION array, dimension (LDA, N)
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
*>          B is DOUBLE PRECISION array, dimension (LDB, N)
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
*> \param[out] ALPHAR
*> \verbatim
*>          ALPHAR is DOUBLE PRECISION array, dimension (N)
*> \endverbatim
*>
*> \param[out] ALPHAI
*> \verbatim
*>          ALPHAI is DOUBLE PRECISION array, dimension (N)
*> \endverbatim
*>
*> \param[out] BETA
*> \verbatim
*>          BETA is DOUBLE PRECISION array, dimension (N)
*>          (ALPHAR(j) + ALPHAI(j)*i)/BETA(j), j=1,...,N, will be the
*>          generalized eigenvalues. Deflated infinite eigenvalues
*>          will set BETA to zero.
*> \endverbatim
*>
*> \param[out] VL
*> \verbatim
*>          VL is DOUBLE PRECISION array, dimension (LDVL, N)
*>          If JOBVL = 'V', the left eigenvectors are stored here.
*> \endverbatim
*>
*> \param[in] LDVL
*> \verbatim
*>          LDVL is INTEGER
*>          The leading dimension of the array VL. LDVL >= 1, and
*>          if JOBVL = 'V', LDVL >= N.
*> \endverbatim
*>
*> \param[out] VR
*> \verbatim
*>          VR is DOUBLE PRECISION array, dimension (LDVR, N)
*>          If JOBVR = 'V', the right eigenvectors are stored here.
*> \endverbatim
*>
*> \param[in] LDVR
*> \verbatim
*>          LDVR is INTEGER
*>          The leading dimension of the array VR. LDVR >= 1, and
*>          if JOBVR = 'V', LDVR >= N.
*> \endverbatim
*>
*> \param[out] WORK
*> \verbatim
*>          WORK is DOUBLE PRECISION array, dimension (MAX(1,LWORK))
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
*> \param[out] JPVT
*> \verbatim
*>          JPVT is INTEGER array, dimension (N)
*>          Pivot indices from preprocessing.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
      SUBROUTINE DGGEV4( JOBVL, JOBVR, N, A, LDA, B, LDB, ALPHAR,
     $                   ALPHAI, BETA, VL, LDVL, VR, LDVR, WORK,
     $                   LWORK, JPVT, INFO )
      IMPLICIT NONE
*
      CHARACTER          JOBVL, JOBVR
      INTEGER            N, LDA, LDB, LDVL, LDVR, LWORK, INFO
      INTEGER            JPVT( * )
      DOUBLE PRECISION   A( LDA, * ), B( LDB, * ), ALPHAR( * ),
     $                   ALPHAI( * ), BETA( * ), VL( LDVL, * ),
     $                   VR( LDVR, * ), WORK( * )
*
      DOUBLE PRECISION   ZERO, ONE
      PARAMETER          ( ZERO = 0.0D0, ONE = 1.0D0 )
*
      LOGICAL            COMPVL, COMPVR, ILASCL, ILBSCL, LDUM( 1 )
      CHARACTER          JOBQZ, JOBVEC, COMPQ, COMPZ
      INTEGER            WORKNEEDED, NINFINITE, IN, I, J, K, LDQRY,
     $                   ILO, IHI, ILEFT, IRIGHT, IWRK, LWRK
      DOUBLE PRECISION   DUMMY( 1 ), TOL, EPS, SAFMIN, SMLNUM, BIGNUM,
     $                   ANRM, ANRMTO, BNRM, BNRMTO, TEMP
*
      LOGICAL            LSAME
      DOUBLE PRECISION   DLANGE, DLAMCH
      EXTERNAL           LSAME, DLANGE, DLAMCH
      EXTERNAL           DGGBAL, DGGBAK, DGGPRP, DGGDEF,
     $                   DGGHD4, DGGHD3, DGEQRF, DORMQR,
     $                   DGERQF, DORMRQ, DLAQZ0, DTGEVC,
     $                   DLASCL, DLASET, XERBLA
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
         INFO = -12
      ELSE IF ( LDVR .LT. 1 .OR. ( COMPVR .AND. LDVR .LT. N ) ) THEN
         INFO = -14
      END IF
      IF ( INFO .NE. 0 ) THEN
         CALL XERBLA( 'DGGEV4', -INFO )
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
*     Workspace queries (reserve 2*N for LSCALE and RSCALE from DGGBAL)
      WORKNEEDED = 1
      IF ( N .GT. 0 ) THEN
         CALL DGGPRP( COMPVL, COMPVR, N, A, LDA, B, LDB, VL, LDVL,
     $                VR, LDVR, DUMMY, -1, JPVT, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 2 * N + INT( DUMMY( 1 ) ) )
         CALL DGGHD4( COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 2 * N + INT( DUMMY( 1 ) ) )
         CALL DGGHD3( COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 2 * N + INT( DUMMY( 1 ) ) )
         CALL DGEQRF( N, N, A, LDA, DUMMY, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 3 * N + INT( DUMMY( 1 ) ) )
         CALL DORMQR( 'L', 'T', N, N, N, A, LDA, DUMMY, DUMMY, LDQRY,
     $                DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 3 * N + INT( DUMMY( 1 ) ) )
         CALL DGERQF( N, N, A, LDA, DUMMY, DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 3 * N + INT( DUMMY( 1 ) ) )
         CALL DORMRQ( 'R', 'T', N, N, N, A, LDA, DUMMY, DUMMY, LDQRY,
     $                DUMMY, -1, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 3 * N + INT( DUMMY( 1 ) ) )
         CALL DLAQZ0( JOBQZ, COMPQ, COMPZ, N, 1, N, A, LDA, B, LDB,
     $                ALPHAR, ALPHAI, BETA, VL, LDVL, VR, LDVR,
     $                DUMMY, -1, 0, INFO )
         WORKNEEDED = MAX( WORKNEEDED, 2 * N + INT( DUMMY( 1 ) ) )
         WORKNEEDED = MAX( WORKNEEDED, 8 * N )
      END IF
*
      IF ( LWORK .EQ. -1 ) THEN
         INFO = 0
         WORK( 1 ) = DBLE( WORKNEEDED )
         RETURN
      END IF
*
      IF ( LWORK .LT. WORKNEEDED ) THEN
         INFO = -16
         CALL XERBLA( 'DGGEV4', -INFO )
         RETURN
      END IF
*
      IF ( N .EQ. 0 ) THEN
         INFO = 0
         WORK( 1 ) = ZERO
         RETURN
      END IF
*
*     Step 0a: Scale A and B if max element is outside [SMLNUM, BIGNUM]
      EPS = DLAMCH( 'P' )
      SAFMIN = DLAMCH( 'S' )
      SMLNUM = SQRT( SAFMIN ) / EPS
      BIGNUM = ONE / SMLNUM
*
      ANRM = DLANGE( 'M', N, N, A, LDA, WORK )
      ANRMTO = ONE
      ILASCL = .FALSE.
      IF ( ( ANRM .GT. ZERO .AND. ANRM .LT. SMLNUM ) .OR.
     $     ANRM .GT. BIGNUM ) THEN
         ILASCL = .TRUE.
      END IF
      IF ( ILASCL ) THEN
         CALL DLASCL( 'G', 0, 0, ANRM, ANRMTO, N, N, A, LDA, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
      BNRM = DLANGE( 'M', N, N, B, LDB, WORK )
      BNRMTO = ONE
      ILBSCL = .FALSE.
      IF ( ( BNRM .GT. ZERO .AND. BNRM .LT. SMLNUM ) .OR.
     $     BNRM .GT. BIGNUM ) THEN
         ILBSCL = .TRUE.
      END IF
      IF ( ILBSCL ) THEN
         CALL DLASCL( 'G', 0, 0, BNRM, BNRMTO, N, N, B, LDB, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
*     Step 0b: Permute A and B to isolate eigenvalues if possible
      ILEFT = 1
      IRIGHT = N + 1
      IWRK = IRIGHT + N
      LWRK = LWORK - 2 * N
      CALL DGGBAL( 'P', N, A, LDA, B, LDB, ILO, IHI, WORK( ILEFT ),
     $             WORK( IRIGHT ), WORK( IWRK ), INFO )
      IF ( INFO .NE. 0 ) THEN
         RETURN
      END IF
*
      NINFINITE = 0
      IF ( ILO .EQ. IHI ) THEN
*        Already triangular after permutation
         IF ( COMPVL ) THEN
            CALL DLASET( 'F', N, N, ZERO, ONE, VL, LDVL )
         END IF
         IF ( COMPVR ) THEN
            CALL DLASET( 'F', N, N, ZERO, ONE, VR, LDVR )
         END IF
         DO I = 1, N
            IF ( B( I, I ) .LT. ZERO ) THEN
               DO J = I, N
                  A( I, J ) = -A( I, J )
                  B( I, J ) = -B( I, J )
               END DO
               IF ( COMPVL ) THEN
                  VL( I, I ) = -ONE
               END IF
            END IF
            ALPHAR( I ) = A( I, I )
            ALPHAI( I ) = ZERO
            BETA( I ) = B( I, I )
         END DO
      ELSE
*        Step 1: Preprocessing
         CALL DGGPRP( COMPVL, COMPVR, N, A, LDA, B, LDB, VL, LDVL,
     $                VR, LDVR, WORK( IWRK ), LWRK, JPVT, INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
         TOL = WORK( IWRK + 1 )
         DO K = 1, N
            IF ( TOL .LT. ABS( B( K, K ) ) ) EXIT
            NINFINITE = NINFINITE + 1
            DO I = 1, NINFINITE
               B( I, K ) = ZERO
            END DO
         END DO
*
*        Step 2: Deflation
         IF ( NINFINITE .GT. 0 ) THEN
            CALL DGGDEF( COMPVL, COMPVR, N, NINFINITE, A, LDA, B, LDB,
     $                   VL, LDVL, VR, LDVR, WORK( IWRK ), LWRK, INFO )
            IF ( INFO .NE. 0 ) THEN
               RETURN
            END IF
         END IF
*
         DO I = 1, NINFINITE
            ALPHAR( I ) = A( I, I )
            ALPHAI( I ) = ZERO
            BETA( I ) = ZERO
         END DO
*
*        Add small perturbation to B if needed
         DO I = NINFINITE + 1, N
            IF ( TOL .GE. ABS( B( I, I ) ) ) THEN
               B( I, I ) = TOL
            END IF
         END DO
*
*        Step 3: Hessenberg-Triangular Reduction (with DGGHD3 fallback)
         CALL DGGHD4( COMPQ, COMPZ, N, NINFINITE + 1, N, A, LDA,
     $                B, LDB, VL, LDVL, VR, LDVR, WORK( IWRK ),
     $                LWRK, INFO )
         IF ( INFO .GT. 0 ) THEN
            K = INFO
            CALL DGGHD3( COMPQ, COMPZ, N, K, N, A, LDA, B, LDB,
     $                   VL, LDVL, VR, LDVR, WORK( IWRK ), LWRK,
     $                   INFO )
         END IF
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
*
*        Step 4: QZ
         IF ( NINFINITE .NE. N ) THEN
            CALL DLAQZ0( JOBQZ, COMPQ, COMPZ, N, NINFINITE + 1, N,
     $                   A, LDA, B, LDB, ALPHAR, ALPHAI, BETA,
     $                   VL, LDVL, VR, LDVR, WORK( IWRK ), LWRK, 0,
     $                   INFO )
            IF ( INFO .NE. 0 ) THEN
               RETURN
            END IF
         END IF
      END IF
*
*     Step 5: Eigenvectors (unblocked DTGEVC)
      IF ( COMPVL .OR. COMPVR ) THEN
         LDUM( 1 ) = .FALSE.
         CALL DTGEVC( JOBVEC, 'B', LDUM, N, A, LDA, B, LDB,
     $                VL, LDVL, VR, LDVR, N, IN, WORK( IWRK ), INFO )
         IF ( INFO .NE. 0 ) THEN
            RETURN
         END IF
      END IF
*
*     Undo permutation balancing and normalize left eigenvectors
      IF ( COMPVL ) THEN
         CALL DGGBAK( 'P', 'L', N, ILO, IHI, WORK( ILEFT ),
     $                WORK( IRIGHT ), N, VL, LDVL, INFO )
         I = 1
         DO WHILE ( I .LE. N )
            TEMP = ZERO
            IF ( ALPHAI( I ) .NE. ZERO ) THEN
               DO J = 1, N
                  TEMP = MAX( TEMP,
     $                   ABS( VL( J, I ) ) + ABS( VL( J, I + 1 ) ) )
               END DO
               IF ( TEMP .GT. ZERO ) THEN
                  TEMP = ONE / TEMP
                  DO J = 1, N
                     VL( J, I ) = VL( J, I ) * TEMP
                     VL( J, I + 1 ) = VL( J, I + 1 ) * TEMP
                  END DO
               END IF
               I = I + 2
            ELSE
               DO J = 1, N
                  TEMP = MAX( TEMP, ABS( VL( J, I ) ) )
               END DO
               IF ( TEMP .GT. ZERO ) THEN
                  TEMP = ONE / TEMP
                  DO J = 1, N
                     VL( J, I ) = VL( J, I ) * TEMP
                  END DO
               END IF
               I = I + 1
            END IF
         END DO
      END IF
*
*     Undo permutation balancing and normalize right eigenvectors
      IF ( COMPVR ) THEN
         CALL DGGBAK( 'P', 'R', N, ILO, IHI, WORK( ILEFT ),
     $                WORK( IRIGHT ), N, VR, LDVR, INFO )
         I = 1
         DO WHILE ( I .LE. N )
            TEMP = ZERO
            IF ( ALPHAI( I ) .NE. ZERO ) THEN
               DO J = 1, N
                  TEMP = MAX( TEMP,
     $                   ABS( VR( J, I ) ) + ABS( VR( J, I + 1 ) ) )
               END DO
               IF ( TEMP .GT. ZERO ) THEN
                  TEMP = ONE / TEMP
                  DO J = 1, N
                     VR( J, I ) = VR( J, I ) * TEMP
                     VR( J, I + 1 ) = VR( J, I + 1 ) * TEMP
                  END DO
               END IF
               I = I + 2
            ELSE
               DO J = 1, N
                  TEMP = MAX( TEMP, ABS( VR( J, I ) ) )
               END DO
               IF ( TEMP .GT. ZERO ) THEN
                  TEMP = ONE / TEMP
                  DO J = 1, N
                     VR( J, I ) = VR( J, I ) * TEMP
                  END DO
               END IF
               I = I + 1
            END IF
         END DO
      END IF
*
*     Undo scaling if necessary
      IF ( ILASCL ) THEN
         CALL DLASCL( 'G', 0, 0, ANRMTO, ANRM, N, 1, ALPHAR, N, INFO )
         CALL DLASCL( 'G', 0, 0, ANRMTO, ANRM, N, 1, ALPHAI, N, INFO )
      END IF
      IF ( ILBSCL ) THEN
         CALL DLASCL( 'G', 0, 0, BNRMTO, BNRM, N, 1, BETA, N, INFO )
      END IF
*
      WORK( 1 ) = DBLE( NINFINITE )
*
      RETURN
      END
