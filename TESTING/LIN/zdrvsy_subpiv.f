*> \brief \b ZDRVSY_SUBPIV
*
*  =========== DOCUMENTATION ===========
*
* Online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*  Definition:
*  ===========
*
*       SUBROUTINE ZDRVSY_SUBPIV( PATH, THRESH, NOUT )
*
*       .. Scalar Arguments ..
*       CHARACTER*3        PATH
*       INTEGER            NOUT
*       DOUBLE PRECISION   THRESH
*       ..
*
*
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> ZDRVSY_SUBPIV tests the driver of one path on matrices whose 1-by-1
*> pivots are subnormal, so that the reciprocal of a pivot can overflow:
*> ZSYSV, ZSYSV_ROOK, ZSYSV_RK, ZSPSV, ZHESV, ZHESV_ROOK, ZHESV_RK or
*> ZHPSV for the path SY, SR, SK, SP, HE, HR, HK or HP.
*>
*> Each matrix is a small multiple of a well conditioned matrix with
*> integer entries and the solution has integer entries, so that the
*> matrix, the solution and the right hand side are exact.  The types
*> are
*>    1.  Diagonally dominant, 1-by-1 pivots
*>    2.  The same with the opposite sign
*>    3.  1-by-1 and 2-by-2 pivots with interchanges
*>    4.  Diagonal, with a right hand side near the smallest number.
*>        Here the solution is not exact but correctly scaled.
*>    5.  As 1, purely imaginary except for a Hermitian diagonal
*>
*> The test ratio is
*>
*>    max| X - XACT | / ( max| XACT | * 64 * EPS )
*>
*> where 64 accounts for the bits that the entries of the matrix lose
*> in the subnormal range.  Nothing is tested if subnormal numbers are
*> flushed to zero.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] PATH
*> \verbatim
*>          PATH is CHARACTER*3
*>          The path name, which selects the driver.
*> \endverbatim
*>
*> \param[in] THRESH
*> \verbatim
*>          THRESH is DOUBLE PRECISION
*>          The threshold value for the test ratios.  A result is
*>          included in the output file if RESULT >= THRESH or if it is
*>          a NaN.
*> \endverbatim
*>
*> \param[in] NOUT
*> \verbatim
*>          NOUT is INTEGER
*>          The unit number for output.
*> \endverbatim
*
*  Authors:
*  ========
*
*> \author Univ. of Tennessee
*> \author Univ. of California Berkeley
*> \author Univ. of Colorado Denver
*> \author NAG Ltd.
*
*> \ingroup complex16_lin
*
*  =====================================================================
      SUBROUTINE ZDRVSY_SUBPIV( PATH, THRESH, NOUT )
      IMPLICIT NONE
*
*  -- LAPACK test routine --
*  -- LAPACK is a software package provided by Univ. of Tennessee,    --
*  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
*
*     .. Scalar Arguments ..
      CHARACTER*3        PATH
      INTEGER            NOUT
      DOUBLE PRECISION   THRESH
*     ..
*
*  =====================================================================
*
*     .. Parameters ..
      DOUBLE PRECISION   ZERO, ONE
      PARAMETER          ( ZERO = 0.0D+0, ONE = 1.0D+0 )
      INTEGER            NMAX, NRHS, NB, LWMAX, NTYPES
      PARAMETER          ( NMAX = 10, NRHS = 2, NB = 3,
     $                   LWMAX = NMAX*NB, NTYPES = 5 )
*     ..
*     .. Local Scalars ..
      LOGICAL            HERM
      CHARACTER          UPLO
      CHARACTER*2        C2
      INTEGER            I, IMAT, INFO, IUPLO, IWORK, J, K, LWORK, N,
     $                   NBMIN0, NB0, NFAIL, NRUN
      DOUBLE PRECISION   EPS, RESULT, SFMIN, UNIT, XNORM
      COMPLEX*16         ANTI, DIAG, OFF1, OFF2
*     ..
*     .. Local Arrays ..
      CHARACTER          UPLOS( 2 )
      INTEGER            IPIV( NMAX )
      COMPLEX*16         A( NMAX, NMAX ), AFAC( NMAX, NMAX ),
     $                   AP( NMAX*( NMAX+1 ) / 2 ), B( NMAX, NRHS ),
     $                   E( NMAX ), WORK( LWMAX ), X( NMAX, NRHS ),
     $                   XACT( NMAX, NRHS )
*     ..
*     .. External Functions ..
      LOGICAL            DISNAN, LSAMEN
      INTEGER            ILAENV
      DOUBLE PRECISION   DLAMCH
      EXTERNAL           DISNAN, DLAMCH, ILAENV, LSAMEN
*     ..
*     .. External Subroutines ..
      EXTERNAL           ALASVM, XLAENV, ZHESV, ZHESV_RK, ZHESV_ROOK,
     $                   ZHPSV, ZLACPY, ZSPSV, ZSYSV, ZSYSV_RK,
     $                   ZSYSV_ROOK, ZTRTTP
*     ..
*     .. Intrinsic Functions ..
      INTRINSIC          ABS, CONJG, DBLE, DCMPLX, MAX, MOD
*     ..
*     .. Scalars in Common ..
      CHARACTER*32       SRNAMT
*     ..
*     .. Common blocks ..
      COMMON             / SRNAMC / SRNAMT
*     ..
*     .. Data statements ..
      DATA               UPLOS / 'U', 'L' /
*     ..
*     .. Executable Statements ..
*
      C2 = PATH( 2: 3 )
      HERM = LSAMEN( 1, C2, 'H' )
      NRUN = 0
      NFAIL = 0
*
      SFMIN = DLAMCH( 'Safe minimum' )
      EPS = DLAMCH( 'Precision' )
      IF( SFMIN*EPS.EQ.ZERO ) THEN
         WRITE( NOUT, FMT = 9998 )PATH
         RETURN
      END IF
*
*     The pivots are about 5*UNIT, and 1 / ( 5*UNIT ) overflows.
*
      UNIT = SFMIN / 64
*
*     Use a small block size, and restore the old one at the end.
*
      NB0 = ILAENV( 1, 'ZSYTRF', ' ', NMAX, -1, -1, -1 )
      NBMIN0 = ILAENV( 2, 'ZSYTRF', ' ', NMAX, -1, -1, -1 )
      CALL XLAENV( 1, NB )
      CALL XLAENV( 2, 2 )
*
      DO 120 N = 1, NMAX
         DO 110 IMAT = 1, NTYPES
*
*           Set the entries of the matrix: DIAG on the diagonal, OFF1
*           and OFF2 next to it, ANTI on the antidiagonal.
*
            DIAG = DCMPLX( 3*UNIT, 4*UNIT )
            IF( HERM )
     $         DIAG = DCMPLX( 5*UNIT, ZERO )
            OFF1 = DCMPLX( UNIT, UNIT )
            OFF2 = DCMPLX( -UNIT, ZERO )
            ANTI = DCMPLX( ZERO, ZERO )
            IF( IMAT.EQ.2 ) THEN
               DIAG = -DIAG
               OFF1 = -OFF1
               OFF2 = -OFF2
            ELSE IF( IMAT.EQ.3 ) THEN
               OFF1 = DCMPLX( ZERO, UNIT )
               OFF2 = ANTI
               ANTI = DCMPLX( 4*UNIT, ZERO )
            ELSE IF( IMAT.EQ.5 ) THEN
               IF( .NOT.HERM )
     $            DIAG = DCMPLX( ZERO, 5*UNIT )
               OFF1 = DCMPLX( ZERO, UNIT )
               OFF2 = DCMPLX( ZERO, -UNIT )
            END IF
*
            DO 20 J = 1, N
               DO 10 I = 1, J
                  A( I, J ) = DCMPLX( ZERO, ZERO )
                  IF( IMAT.EQ.4 ) THEN
*
*                    1 / A( I, I ) is representable here.
*
                     IF( I.EQ.J .AND. ( HERM .OR. MOD( I, 3 ).EQ.0 ) )
     $                  THEN
                        A( I, J ) = DCMPLX( 0.75D+0*SFMIN, ZERO )
                     ELSE IF( I.EQ.J .AND. MOD( I, 3 ).EQ.1 ) THEN
                        A( I, J ) = DCMPLX( ZERO, 0.75D+0*SFMIN )
                     ELSE IF( I.EQ.J ) THEN
                        A( I, J ) = DCMPLX( 0.375D+0*SFMIN,
     $                              0.5D+0*SFMIN )
                     END IF
                  ELSE IF( I.EQ.J ) THEN
                     IF( IMAT.NE.3 .OR. MOD( I, 4 ).EQ.1 .OR.
     $                   2*I.EQ.N+1 )A( I, J ) = DIAG
                  ELSE IF( I+J.EQ.N+1 .AND. IMAT.EQ.3 ) THEN
                     A( I, J ) = ANTI
                  ELSE IF( J-I.EQ.1 ) THEN
                     A( I, J ) = OFF1
                  ELSE IF( J-I.EQ.2 ) THEN
                     A( I, J ) = OFF2
                  END IF
                  A( J, I ) = A( I, J )
                  IF( HERM .AND. I.NE.J )
     $               A( J, I ) = CONJG( A( I, J ) )
   10          CONTINUE
   20       CONTINUE
*
*           Set the solution and the right hand side.
*
            XNORM = ZERO
            DO 50 J = 1, NRHS
               DO 30 I = 1, N
                  IF( IMAT.EQ.4 ) THEN
                     B( I, J ) = DCMPLX( J*( SFMIN*EPS ), ZERO )
                     XACT( I, J ) = ( J*EPS ) /
     $                              ( ( ONE / SFMIN )*A( I, I ) )
                  ELSE
                     B( I, J ) = DCMPLX( ZERO, ZERO )
                     XACT( I, J ) = DCMPLX( DBLE( I ), DBLE( -J ) )
                  END IF
                  XNORM = MAX( XNORM, ABS( XACT( I, J ) ) )
   30          CONTINUE
               IF( IMAT.NE.4 ) THEN
                  DO 45 K = 1, N
                     DO 40 I = 1, N
                        B( I, J ) = B( I, J ) + A( I, K )*XACT( K, J )
   40                CONTINUE
   45             CONTINUE
               END IF
   50       CONTINUE
*
            DO 100 IUPLO = 1, 2
               UPLO = UPLOS( IUPLO )
*
*              Solve, first with the minimum workspace, for the
*              unblocked factorization and xSYTRS, then with enough for
*              xLASYF and xSYTRS2.
*
               DO 90 IWORK = 1, 2
                  LWORK = 1
                  IF( IWORK.EQ.2 )
     $               LWORK = LWMAX
                  CALL ZLACPY( 'Full', N, N, A, NMAX, AFAC, NMAX )
                  CALL ZLACPY( 'Full', N, NRHS, B, NMAX, X, NMAX )
                  CALL ZTRTTP( UPLO, N, A, NMAX, AP, INFO )
                  IF( LSAMEN( 2, C2, 'SY' ) ) THEN
                     SRNAMT = 'ZSYSV'
                     CALL ZSYSV( UPLO, N, NRHS, AFAC, NMAX,
     $                           IPIV, X, NMAX, WORK, LWORK,
     $                           INFO )
                  ELSE IF( LSAMEN( 2, C2, 'SR' ) ) THEN
                     SRNAMT = 'ZSYSV_ROOK'
                     CALL ZSYSV_ROOK( UPLO, N, NRHS, AFAC, NMAX,
     $                                IPIV, X, NMAX, WORK, LWORK,
     $                                INFO )
                  ELSE IF( LSAMEN( 2, C2, 'SK' ) ) THEN
                     SRNAMT = 'ZSYSV_RK'
                     CALL ZSYSV_RK( UPLO, N, NRHS, AFAC, NMAX,
     $                              E, IPIV, X, NMAX, WORK, LWORK,
     $                              INFO )
                  ELSE IF( LSAMEN( 2, C2, 'SP' ) ) THEN
                     SRNAMT = 'ZSPSV'
                     CALL ZSPSV( UPLO, N, NRHS, AP, IPIV, X, NMAX,
     $                           INFO )
                  ELSE IF( LSAMEN( 2, C2, 'HE' ) ) THEN
                     SRNAMT = 'ZHESV'
                     CALL ZHESV( UPLO, N, NRHS, AFAC, NMAX,
     $                           IPIV, X, NMAX, WORK, LWORK,
     $                           INFO )
                  ELSE IF( LSAMEN( 2, C2, 'HR' ) ) THEN
                     SRNAMT = 'ZHESV_ROOK'
                     CALL ZHESV_ROOK( UPLO, N, NRHS, AFAC, NMAX,
     $                                IPIV, X, NMAX, WORK, LWORK,
     $                                INFO )
                  ELSE IF( LSAMEN( 2, C2, 'HK' ) ) THEN
                     SRNAMT = 'ZHESV_RK'
                     CALL ZHESV_RK( UPLO, N, NRHS, AFAC, NMAX,
     $                              E, IPIV, X, NMAX, WORK, LWORK,
     $                              INFO )
                  ELSE IF( LSAMEN( 2, C2, 'HP' ) ) THEN
                     SRNAMT = 'ZHPSV'
                     CALL ZHPSV( UPLO, N, NRHS, AP, IPIV, X, NMAX,
     $                           INFO )
                  END IF
*
*                 Compare with the exact solution.
*
                  RESULT = ZERO
                  DO 70 J = 1, NRHS
                     DO 60 I = 1, N
                        IF( .NOT.DISNAN( RESULT ) )
     $                     RESULT = MAX( ABS( X( I, J )-XACT( I, J ) ),
     $                              RESULT )
                        IF( DISNAN( ABS( X( I, J ) ) ) )
     $                     RESULT = ABS( X( I, J ) )
   60                CONTINUE
   70             CONTINUE
                  RESULT = ( RESULT / XNORM ) / ( 64*EPS )
*
                  IF( INFO.NE.0 .OR. RESULT.GE.THRESH .OR.
     $                DISNAN( RESULT ) ) THEN
                     WRITE( NOUT, FMT = 9999 )SRNAMT, UPLO, N, IMAT,
     $                  LWORK, INFO, RESULT
                     NFAIL = NFAIL + 1
                  END IF
                  NRUN = NRUN + 1
   90          CONTINUE
  100       CONTINUE
  110    CONTINUE
  120 CONTINUE
*
      CALL XLAENV( 1, NB0 )
      CALL XLAENV( 2, NBMIN0 )
*
*     Print a summary of the results.
*
      CALL ALASVM( PATH, NOUT, NFAIL, NRUN, 0 )
*
 9999 FORMAT( 1X, A10, ', subnormal pivots, UPLO=''', A1, ''', N =', I3,
     $      ', type', I2, ', LWORK =', I3, ', INFO =', I3, ', ratio =',
     $      G12.5 )
 9998 FORMAT( 1X, A3, ' drivers: subnormal numbers are flushed to ',
     $      'zero, subnormal pivots are not tested' )
      RETURN
*
*     End of ZDRVSY_SUBPIV
*
      END
