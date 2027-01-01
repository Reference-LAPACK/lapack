*> \brief \b DLASDZ splits a bidiagonal matrix for divide and conquer, or performs one zero-shift QR sweep. Used by dbdsdc.
*
*  =========== DOCUMENTATION ===========
*
* Online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*> Download DLASDZ + dependencies
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.tgz?format=tgz&filename=/lapack/lapack_routine/dlasdz.f">
*> [TGZ]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.zip?format=zip&filename=/lapack/lapack_routine/dlasdz.f">
*> [ZIP]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.txt?format=txt&filename=/lapack/lapack_routine/dlasdz.f">
*> [TXT]</a>
*
*  Definition:
*  ===========
*
*       SUBROUTINE DLASDZ( JOB, ISWP, SMLSIZ, N, D, E, S, W, DONE )
*
*       .. Scalar Arguments ..
*       CHARACTER          JOB
*       LOGICAL            DONE
*       INTEGER            ISWP, N, SMLSIZ
*       ..
*       .. Array Arguments ..
*       DOUBLE PRECISION   D( * ), E( * ), S( N, * ), W( N, * )
*       ..
*
*
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> DLASDZ prepares an N-by-N upper bidiagonal matrix B for divide and
*> conquer with accurate small singular values.
*>
*> If JOB = 'S', it splits B at negligible superdiagonal elements into
*> diagonal blocks, and finds out which of them can be left to DLASD0.
*> DLASD0 finds each singular value with an error of about EPS times the
*> largest one of the block, which is at most 2*NORM, where NORM is the
*> largest absolute value of an element. So it is used if a lower bound
*> for the smallest one is at least SQRT( EPS )*NORM. Then the relative
*> error of DLASD0 is at most a modest multiple of SQRT( EPS ).
*>
*> If JOB = 'Q', it performs one implicit zero-shift QR sweep,
*> B := Q**T * B * P, as in DBDSQR, on each other block. The sweep starts
*> from the larger end of the block and moves its small singular values
*> to the other end, so that after some sweeps they can be split off.
*>
*> All decisions are made with JOB = 'S' and are kept in S. A caller
*> without space for the rotations can therefore call DLASDZ with
*> JOB = 'Q' again later, on a copy of B, and gets the rotations of the
*> same sweeps, equal up to rounding errors of this computation.
*>
*> The elements of B must be finite, and B must be scaled, so that
*> nothing overflows here. DBDSDC divides B by the largest absolute value
*> of an element before the first call.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] JOB
*> \verbatim
*>          JOB is CHARACTER*1
*>          = 'S':  Split B.
*>          = 'Q':  Perform a zero-shift QR sweep.
*> \endverbatim
*>
*> \param[in] ISWP
*> \verbatim
*>          ISWP is INTEGER
*>          The number of the sweep, ISWP >= 1. The call with JOB = 'S'
*>          comes before the one with JOB = 'Q' and the same ISWP.
*> \endverbatim
*>
*> \param[in] SMLSIZ
*> \verbatim
*>          SMLSIZ is INTEGER
*>          Blocks of an order of at most SMLSIZ are left to DLASDQ.
*>          Not referenced if JOB = 'Q'.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrix B.  N >= 1.
*> \endverbatim
*>
*> \param[in,out] D
*> \verbatim
*>          D is DOUBLE PRECISION array, dimension (N)
*>          The diagonal elements of B. Not changed if JOB = 'S'.
*> \endverbatim
*>
*> \param[in,out] E
*> \verbatim
*>          E is DOUBLE PRECISION array, dimension (N-1)
*>          The superdiagonal elements of B. Not changed if JOB = 'S'.
*>          E(I) is not referenced any more once B is split there.
*> \endverbatim
*>
*> \param[in,out] S
*> \verbatim
*>          S is DOUBLE PRECISION array, dimension (N,4)
*>          How B is split. For 1 <= I < N, S(I,1) is the number of the
*>          sweep before which B was split at E(I), or 0 if it was not.
*>          S(I,2) and S(I,3) are the directions in which the two blocks
*>          that were made by this, B(.:I,.:I) and B(I+1:.,I+1:.), are
*>          swept: 1 from top to bottom, -1 from bottom to top. As in
*>          DBDSQR a block keeps its direction until it is split.
*>          S(I,4) belongs to the block that now ends at row I. It is the
*>          number of the sweep from which on this block is not swept any
*>          more, or 0 if it still has to be. A block is not swept if its
*>          order is at most SMLSIZ or if it can be left to DLASD0.
*>          B as a whole is left to DLASD0 only if ISWP = 1, because
*>          DBDSDC has no workspace for it after a sweep.
*>          Before the first call set S to 0, and S(N,2) to 1 or -1, the
*>          direction for B as a whole.
*>          S is not changed if JOB = 'Q'.
*> \endverbatim
*>
*> \param[out] W
*> \verbatim
*>          W is DOUBLE PRECISION array, dimension (N,8)
*>          If JOB = 'Q', the cosines and sines of the sweep. Then
*>          CALL DLASR( 'L', 'V', 'B', N, K, W(1,1), W(1,2), U, LDU )
*>          CALL DLASR( 'L', 'V', 'F', N, K, W(1,5), W(1,6), U, LDU )
*>          overwrite U by Q * U, and
*>          CALL DLASR( 'R', 'V', 'B', K, N, W(1,3), W(1,4), VT, LDVT )
*>          CALL DLASR( 'R', 'V', 'F', K, N, W(1,7), W(1,8), VT, LDVT )
*>          overwrite VT by VT * P**T.
*>          Not referenced if JOB = 'S'.
*> \endverbatim
*>
*> \param[out] DONE
*> \verbatim
*>          DONE is LOGICAL
*>          If JOB = 'S', .FALSE. if there is a block that still has to
*>          be swept. Not referenced if JOB = 'Q'.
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
*> \ingroup lasdz
*
*  =====================================================================
      SUBROUTINE DLASDZ( JOB, ISWP, SMLSIZ, N, D, E, S, W, DONE )
      IMPLICIT NONE
*
*  -- LAPACK auxiliary routine --
*  -- LAPACK is a software package provided by Univ. of Tennessee,    --
*  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
*
*     .. Scalar Arguments ..
      CHARACTER          JOB
      LOGICAL            DONE
      INTEGER            ISWP, N, SMLSIZ
*     ..
*     .. Array Arguments ..
      DOUBLE PRECISION   D( * ), E( * ), S( N, * ), W( N, * )
*     ..
*
*  =====================================================================
*
*     .. Parameters ..
      DOUBLE PRECISION   ONE, ZERO
      PARAMETER          ( ONE = 1.0D+0, ZERO = 0.0D+0 )
*     ..
*     .. Local Scalars ..
      INTEGER            I, I1, I2, IE, INC, J, JE, K, L
      DOUBLE PRECISION   CS, DIR, DIROLD, EPS, H, MU, NORM, OLDCS,
     $                   OLDSN, R, SMIN, SMIN2, SN, SWP, TOL
*     ..
*     .. External Functions ..
      LOGICAL            LSAME
      DOUBLE PRECISION   DLAMCH
      EXTERNAL           LSAME, DLAMCH
*     ..
*     .. External Subroutines ..
      EXTERNAL           DLARTG, DLASET
*     ..
*     .. Intrinsic Functions ..
      INTRINSIC          ABS, DBLE, INT, MAX, MIN, SQRT
*     ..
*     .. Executable Statements ..
*
      SWP = DBLE( ISWP )
      IF( LSAME( JOB, 'S' ) ) THEN
         EPS = DLAMCH( 'Epsilon' )
         TOL = SQRT( EPS )
         DONE = .TRUE.
         I1 = 1
         DO 30 I2 = 1, N
            IF( I2.LT.N .AND. S( I2, 1 ).EQ.ZERO )
     $         GO TO 30
            IF( S( I2, 4 ).EQ.ZERO ) THEN
*
*              B( I1:I2, I1:I2 ) is a block. It was made by the later one
*              of the splits at its ends.
*
               DIR = S( I2, 2 )
               IF( I1.GT.1 ) THEN
                  IF( S( I1-1, 1 ).GT.S( I2, 1 ) )
     $               DIR = S( I1-1, 3 )
               END IF
*
*              Go through the block from its larger end. J is the first
*              row of the current part of it and I the last one so far.
*              Without E( IE ) each singular value changes by a factor of
*              at most 1 + ABS( E( IE ) ) / MU, see DBDSQR.
*
               INC = INT( DIR )
               I = I1
               IF( INC.LT.0 )
     $            I = I2
               J = I
               JE = 0
               DIROLD = DIR
               MU = ABS( D( I ) )
               SMIN = MU
               NORM = MU
               DO 20 L = I1, I2
                  IE = I + MIN( INC, 0 )
                  IF( L.LT.I2 ) THEN
                     H = ABS( E( IE ) )
                     IF( H.GT.MIN( EPS*NORM, TOL*MU ) ) THEN
                        I = I + INC
                        NORM = MAX( NORM, ABS( D( I ) ), H )
                        MU = ABS( D( I ) )*( MU / ( MU+H ) )
                        SMIN = MIN( SMIN, MU )
                        GO TO 20
                     END IF
                  END IF
*
*                 The part from J to I is a block now. 1 / SMIN is the
*                 1-norm or the infinity-norm of its inverse, and
*                 1 / SMIN2, from the other end, is the other one. So
*                 its smallest singular value is at least
*                 SQRT( SMIN*SMIN2 ), and its largest at most 2*NORM.
*
                  MU = ABS( D( I ) )
                  SMIN2 = MU
                  DO 10 K = I - INC, J, -INC
                     H = ABS( E( K+MIN( INC, 0 ) ) )
                     MU = ABS( D( K ) )*( MU / ( MU+H ) )
                     SMIN2 = MIN( SMIN2, MU )
   10             CONTINUE
*
*                 If it has to be swept, do this from the larger end
*                 diagonal element towards the smaller one. B as a whole
*                 is accepted only before the first sweep, as DBDSDC has
*                 no space for DLASD0 on all of B next to a copy of it.
*
                  K = MAX( I, J )
                  DIR = ONE
                  IF( ABS( D( MIN( I, J ) ) ).LT.ABS( D( K ) ) )
     $               DIR = -ONE
                  IF( ABS( I-J ).LT.SMLSIZ .OR.
     $                ( SQRT( SMIN )*SQRT( SMIN2 ).GE.TOL*NORM .AND.
     $                ( ISWP.EQ.1 .OR. ABS( I-J ).LT.N-1 ) ) ) THEN
                     S( K, 4 ) = SWP
                  ELSE
                     DONE = .FALSE.
                  END IF
                  IF( JE.GT.0 ) THEN
                     S( JE, 1 ) = SWP
                     IF( INC.GT.0 ) THEN
                        S( JE, 2 ) = DIROLD
                        S( JE, 3 ) = DIR
                     ELSE
                        S( JE, 2 ) = DIR
                        S( JE, 3 ) = DIROLD
                     END IF
                  END IF
                  IF( L.LT.I2 ) THEN
                     DIROLD = DIR
                     JE = IE
                     I = I + INC
                     J = I
                     MU = ABS( D( I ) )
                     SMIN = MU
                     NORM = MU
                  END IF
   20          CONTINUE
            END IF
            I1 = I2 + 1
   30    CONTINUE
*
      ELSE
*
*        Zero-shift QR sweep, see DBDSQR. A block that is not swept, and
*        in W( :, 1:4 ) or W( :, 5:8 ) one that is swept in the other
*        direction, has rotations by a zero angle.
*
         DO 40 K = 1, 7, 2
            CALL DLASET( 'A', N, 1, ONE, ONE, W( 1, K ), N )
            CALL DLASET( 'A', N, 1, ZERO, ZERO, W( 1, K+1 ), N )
   40    CONTINUE
         I1 = 1
         DO 60 I2 = 1, N
            IF( I2.LT.N .AND. ( S( I2, 1 ).EQ.ZERO .OR.
     $          S( I2, 1 ).GT.SWP ) )GO TO 60
            IF( I1.LT.I2 .AND. ( S( I2, 4 ).EQ.ZERO .OR.
     $          S( I2, 4 ).GT.SWP ) ) THEN
               DIR = S( I2, 2 )
               IF( I1.GT.1 ) THEN
                  IF( S( I1-1, 1 ).GT.S( I2, 1 ) )
     $               DIR = S( I1-1, 3 )
               END IF
               INC = INT( DIR )
               I = I1
               IF( INC.LT.0 )
     $            I = I2
               CS = ONE
               OLDCS = ONE
               DO 50 L = I1, I2 - 1
                  IE = I + MIN( INC, 0 )
                  CALL DLARTG( D( I )*CS, E( IE ), CS, SN, R )
                  IF( L.GT.I1 )
     $               E( IE-INC ) = OLDSN*R
                  CALL DLARTG( OLDCS*R, D( I+INC )*SN, OLDCS, OLDSN,
     $                         D( I ) )
                  IF( INC.GT.0 ) THEN
                     W( I, 1 ) = OLDCS
                     W( I, 2 ) = -OLDSN
                     W( I, 3 ) = CS
                     W( I, 4 ) = -SN
                  ELSE
                     W( IE, 5 ) = CS
                     W( IE, 6 ) = SN
                     W( IE, 7 ) = OLDCS
                     W( IE, 8 ) = OLDSN
                  END IF
                  I = I + INC
   50          CONTINUE
               H = D( I )*CS
               D( I ) = H*OLDCS
               E( IE ) = H*OLDSN
            END IF
            I1 = I2 + 1
   60    CONTINUE
      END IF
*
      RETURN
*
*     End of DLASDZ
*
      END
