*> \brief \b DBDSDC
*
*  =========== DOCUMENTATION ===========
*
* Online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*> Download DBDSDC + dependencies
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.tgz?format=tgz&filename=/lapack/lapack_routine/dbdsdc.f">
*> [TGZ]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.zip?format=zip&filename=/lapack/lapack_routine/dbdsdc.f">
*> [ZIP]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.txt?format=txt&filename=/lapack/lapack_routine/dbdsdc.f">
*> [TXT]</a>
*
*  Definition:
*  ===========
*
*       SUBROUTINE DBDSDC( UPLO, COMPQ, N, D, E, U, LDU, VT, LDVT, Q, IQ,
*                          WORK, IWORK, INFO )
*
*       .. Scalar Arguments ..
*       CHARACTER          COMPQ, UPLO
*       INTEGER            INFO, LDU, LDVT, N
*       ..
*       .. Array Arguments ..
*       INTEGER            IQ( * ), IWORK( * )
*       DOUBLE PRECISION   D( * ), E( * ), Q( * ), U( LDU, * ),
*      $                   VT( LDVT, * ), WORK( * )
*       ..
*
*
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> DBDSDC computes the singular value decomposition (SVD) of a real
*> N-by-N (upper or lower) bidiagonal matrix B:  B = U * S * VT,
*> using a divide and conquer method, where S is a diagonal matrix
*> with non-negative diagonal elements (the singular values of B), and
*> U and VT are orthogonal matrices of left and right singular vectors,
*> respectively. DBDSDC can be used to compute all singular values,
*> and optionally, singular vectors or singular vectors in compact form.
*>
*> The accuracy of small singular values depends on COMPQ. Let EPS be the
*> relative machine precision and NORM the largest singular value.
*> If COMPQ = 'N', each one has a high relative accuracy.
*> If COMPQ = 'I', the relative error of each one is expected to be at
*> most a modest multiple of SQRT( EPS ). Divide and conquer has an error
*> of about EPS times the norm of the matrix in each singular value. So
*> it is only applied to diagonal blocks of B whose smallest singular
*> value is at least about SQRT( EPS ) times their norm. Where needed,
*> zero-shift QR sweeps, which keep relative accuracy, separate such
*> blocks first, and DLASDQ solves a block that they do not separate.
*> So if there are singular values below about SQRT( EPS )*NORM, QR
*> iteration is used for a part of B or for all of it, and this can take
*> several times longer than divide and conquer alone.
*> If COMPQ = 'P', the error of each one is about EPS*NORM. So those below
*> this can be quite different, without any correct digit.
*> Values so small that the square of their ratio to NORM underflows, or
*> that are below the underflow threshold themselves, can be less
*> accurate. If COMPQ = 'I' or 'P' and N is at most SMLSIZ (see Q,
*> usually 25), B is not scaled, and each value can have a further error
*> of about 6*N**2 times the underflow threshold.
*>
*> The code currently calls DLASDQ if singular values only are desired.
*> However, it can be slightly modified to compute singular values
*> using the divide and conquer method.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] UPLO
*> \verbatim
*>          UPLO is CHARACTER*1
*>          = 'U':  B is upper bidiagonal.
*>          = 'L':  B is lower bidiagonal.
*> \endverbatim
*>
*> \param[in] COMPQ
*> \verbatim
*>          COMPQ is CHARACTER*1
*>          Specifies whether singular vectors are to be computed
*>          as follows:
*>          = 'N':  Compute singular values only;
*>          = 'P':  Compute singular values and compute singular
*>                  vectors in compact form;
*>          = 'I':  Compute singular values and singular vectors.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrix B.  N >= 0.
*> \endverbatim
*>
*> \param[in,out] D
*> \verbatim
*>          D is DOUBLE PRECISION array, dimension (N)
*>          On entry, the n diagonal elements of the bidiagonal matrix B.
*>          On exit, if INFO=0, the singular values of B.
*> \endverbatim
*>
*> \param[in,out] E
*> \verbatim
*>          E is DOUBLE PRECISION array, dimension (N-1)
*>          On entry, the elements of E contain the offdiagonal
*>          elements of the bidiagonal matrix whose SVD is desired.
*>          On exit, E has been destroyed.
*> \endverbatim
*>
*> \param[out] U
*> \verbatim
*>          U is DOUBLE PRECISION array, dimension (LDU,N)
*>          If  COMPQ = 'I', then:
*>             On exit, if INFO = 0, U contains the left singular vectors
*>             of the bidiagonal matrix.
*>          For other values of COMPQ, U is not referenced.
*> \endverbatim
*>
*> \param[in] LDU
*> \verbatim
*>          LDU is INTEGER
*>          The leading dimension of the array U.  LDU >= 1.
*>          If singular vectors are desired, then LDU >= max( 1, N ).
*> \endverbatim
*>
*> \param[out] VT
*> \verbatim
*>          VT is DOUBLE PRECISION array, dimension (LDVT,N)
*>          If  COMPQ = 'I', then:
*>             On exit, if INFO = 0, VT**T contains the right singular
*>             vectors of the bidiagonal matrix.
*>          For other values of COMPQ, VT is not referenced.
*> \endverbatim
*>
*> \param[in] LDVT
*> \verbatim
*>          LDVT is INTEGER
*>          The leading dimension of the array VT.  LDVT >= 1.
*>          If singular vectors are desired, then LDVT >= max( 1, N ).
*> \endverbatim
*>
*> \param[out] Q
*> \verbatim
*>          Q is DOUBLE PRECISION array, dimension (LDQ)
*>          If  COMPQ = 'P', then:
*>             On exit, if INFO = 0, Q and IQ contain the left
*>             and right singular vectors in a compact form,
*>             requiring O(N log N) space instead of 2*N**2.
*>             In particular, Q contains all the DOUBLE PRECISION data in
*>             LDQ >= N*(11 + 2*SMLSIZ + 8*INT(LOG_2(N/(SMLSIZ+1))))
*>             words of memory, where SMLSIZ is returned by ILAENV and
*>             is equal to the maximum size of the subproblems at the
*>             bottom of the computation tree (usually about 25).
*>          For other values of COMPQ, Q is not referenced.
*> \endverbatim
*>
*> \param[out] IQ
*> \verbatim
*>          IQ is INTEGER array, dimension (LDIQ)
*>          If  COMPQ = 'P', then:
*>             On exit, if INFO = 0, Q and IQ contain the left
*>             and right singular vectors in a compact form,
*>             requiring O(N log N) space instead of 2*N**2.
*>             In particular, IQ contains all INTEGER data in
*>             LDIQ >= N*(3 + 3*INT(LOG_2(N/(SMLSIZ+1))))
*>             words of memory, where SMLSIZ is returned by ILAENV and
*>             is equal to the maximum size of the subproblems at the
*>             bottom of the computation tree (usually about 25).
*>          For other values of COMPQ, IQ is not referenced.
*> \endverbatim
*>
*> \param[out] WORK
*> \verbatim
*>          WORK is DOUBLE PRECISION array, dimension (MAX(1,LWORK))
*>          If COMPQ = 'N' then LWORK >= (4 * N).
*>          If COMPQ = 'P' then LWORK >= (6 * N).
*>          If COMPQ = 'I' then LWORK >= (3 * N**2 + 4 * N).
*> \endverbatim
*>
*> \param[out] IWORK
*> \verbatim
*>          IWORK is INTEGER array, dimension (8*N)
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*>                INFO = -4 or -5 if D or E contains a NaN or an
*>                infinity; XERBLA is not called in that case.
*>          > 0:  The algorithm failed to compute a singular value.
*>                The update process of divide and conquer failed, or
*>                DLASDQ did not converge.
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
*> \ingroup bdsdc
*
*> \par Contributors:
*  ==================
*>
*>     Ming Gu and Huan Ren, Computer Science Division, University of
*>     California at Berkeley, USA
*>
*  =====================================================================
      SUBROUTINE DBDSDC( UPLO, COMPQ, N, D, E, U, LDU, VT, LDVT, Q,
     $                   IQ,
     $                   WORK, IWORK, INFO )
      IMPLICIT NONE
*
*  -- LAPACK computational routine --
*  -- LAPACK is a software package provided by Univ. of Tennessee,    --
*  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
*
*     .. Scalar Arguments ..
      CHARACTER          COMPQ, UPLO
      INTEGER            INFO, LDU, LDVT, N
*     ..
*     .. Array Arguments ..
      INTEGER            IQ( * ), IWORK( * )
      DOUBLE PRECISION   D( * ), E( * ), Q( * ), U( LDU, * ),
     $                   VT( LDVT, * ), WORK( * )
*     ..
*
*  =====================================================================
*  Changed dimension statement in comment describing E from (N) to
*  (N-1).  Sven, 17 Feb 05.
*  =====================================================================
*
*     .. Parameters ..
      DOUBLE PRECISION   ZERO, ONE, TWO
      PARAMETER          ( ZERO = 0.0D+0, ONE = 1.0D+0, TWO = 2.0D+0 )
*
*     NB is the number of columns of U and rows of VT to which the
*     rotations of the QR sweeps are applied at a time.
*
      INTEGER            NB
      PARAMETER          ( NB = 64 )
*     ..
*     .. Local Scalars ..
      LOGICAL            DONE
      INTEGER            DIFL, DIFR, GIVCOL, GIVNUM, GIVPTR, I, IC,
     $                   ICOMPQ, IERR, II, IS, IU, IUPLO, IVT, J, K, KK,
     $                   MLVL, NM1, NSIZE, PERM, POLES, QSTART, SMLSIZ,
     $                   SMLSZP, SQRE, START, WSTART, Z
      INTEGER            ICOPY, ISPLIT, IW, L, MAXSWP, NSWP
      DOUBLE PRECISION   CS, EPS, ORGNRM, P, R, SN
*     ..
*     .. External Functions ..
      LOGICAL            DISNAN, LSAME
      INTEGER            ILAENV
      DOUBLE PRECISION   DASUM, DLAMCH, DLANGE, DLANST
      EXTERNAL           LSAME, ILAENV, DASUM, DLAMCH, DLANGE, DLANST,
     $                   DISNAN
*     ..
*     .. External Subroutines ..
      EXTERNAL           DCOPY, DLARTG, DLASCL, DLASD0, DLASDA,
     $                   DLASDQ, DLASDZ,
     $                   DLASET, DLASR, DSWAP, XERBLA
*     ..
*     .. Intrinsic Functions ..
      INTRINSIC          ABS, DBLE, HUGE, INT, LOG, MAX, MIN, SIGN,
     $                   SQRT
*     ..
*     .. Executable Statements ..
*
*     Test the input parameters.
*
      INFO = 0
*
      IUPLO = 0
      IF( LSAME( UPLO, 'U' ) )
     $   IUPLO = 1
      IF( LSAME( UPLO, 'L' ) )
     $   IUPLO = 2
      IF( LSAME( COMPQ, 'N' ) ) THEN
         ICOMPQ = 0
      ELSE IF( LSAME( COMPQ, 'P' ) ) THEN
         ICOMPQ = 1
      ELSE IF( LSAME( COMPQ, 'I' ) ) THEN
         ICOMPQ = 2
      ELSE
         ICOMPQ = -1
      END IF
      IF( IUPLO.EQ.0 ) THEN
         INFO = -1
      ELSE IF( ICOMPQ.LT.0 ) THEN
         INFO = -2
      ELSE IF( N.LT.0 ) THEN
         INFO = -3
      ELSE IF( ( LDU.LT.1 ) .OR. ( ( ICOMPQ.EQ.2 ) .AND. ( LDU.LT.
     $         N ) ) ) THEN
         INFO = -7
      ELSE IF( ( LDVT.LT.1 ) .OR. ( ( ICOMPQ.EQ.2 ) .AND. ( LDVT.LT.
     $         N ) ) ) THEN
         INFO = -9
      END IF
      IF( INFO.NE.0 ) THEN
         CALL XERBLA( 'DBDSDC', -INFO )
         RETURN
      END IF
*
*     Quick return if possible
*
      IF( N.EQ.0 )
     $   RETURN
*
*     Return INFO = -4 or -5, without calling XERBLA, if D or E
*     contains a NaN or an infinity.
*
      ORGNRM = DLANGE( 'M', N, 1, D, N, WORK )
      IF( DISNAN( ORGNRM ) .OR. ORGNRM.GT.DLAMCH( 'Overflow' ) ) THEN
         INFO = -4
         RETURN
      END IF
      ORGNRM = DLANGE( 'M', N-1, 1, E, MAX( 1, N-1 ), WORK )
      IF( DISNAN( ORGNRM ) .OR. ORGNRM.GT.DLAMCH( 'Overflow' ) ) THEN
         INFO = -5
         RETURN
      END IF
*
      SMLSIZ = ILAENV( 9, 'DBDSDC', ' ', 0, 0, 0, 0 )
      IF( N.EQ.1 ) THEN
         IF( ICOMPQ.EQ.1 ) THEN
            Q( 1 ) = SIGN( ONE, D( 1 ) )
            Q( 1+SMLSIZ*N ) = ONE
         ELSE IF( ICOMPQ.EQ.2 ) THEN
            U( 1, 1 ) = SIGN( ONE, D( 1 ) )
            VT( 1, 1 ) = ONE
         END IF
         D( 1 ) = ABS( D( 1 ) )
         RETURN
      END IF
      NM1 = N - 1
*
*     If matrix lower bidiagonal, rotate to be upper bidiagonal
*     by applying Givens rotations on the left
*
      WSTART = 1
      QSTART = 3
      IF( ICOMPQ.EQ.1 ) THEN
         CALL DCOPY( N, D, 1, Q( 1 ), 1 )
         CALL DCOPY( N-1, E, 1, Q( N+1 ), 1 )
      END IF
      IF( IUPLO.EQ.2 ) THEN
         QSTART = 5
         IF( ICOMPQ .EQ. 2 ) WSTART = 2*N - 1
         DO 10 I = 1, N - 1
            CALL DLARTG( D( I ), E( I ), CS, SN, R )
            D( I ) = R
            E( I ) = SN*D( I+1 )
            D( I+1 ) = CS*D( I+1 )
            IF( ICOMPQ.EQ.1 ) THEN
               Q( I+2*N ) = CS
               Q( I+3*N ) = SN
            ELSE IF( ICOMPQ.EQ.2 ) THEN
               WORK( I ) = CS
               WORK( NM1+I ) = -SN
            END IF
   10    CONTINUE
      END IF
*
*     If ICOMPQ = 0, use DLASDQ to compute the singular values.
*
      IF( ICOMPQ.EQ.0 ) THEN
*        Ignore WSTART, instead using WORK( 1 ), since the two vectors
*        for CS and -SN above are added only if ICOMPQ == 2,
*        and adding them exceeds documented WORK size of 4*n.
         CALL DLASDQ( 'U', 0, N, 0, 0, 0, D, E, VT, LDVT, U, LDU, U,
     $                LDU, WORK( 1 ), INFO )
         GO TO 40
      END IF
*
*     If N is smaller than the minimum divide size SMLSIZ, then solve
*     the problem with another solver.
*
      IF( N.LE.SMLSIZ ) THEN
         IF( ICOMPQ.EQ.2 ) THEN
            CALL DLASET( 'A', N, N, ZERO, ONE, U, LDU )
            CALL DLASET( 'A', N, N, ZERO, ONE, VT, LDVT )
            CALL DLASDQ( 'U', 0, N, N, N, 0, D, E, VT, LDVT, U, LDU,
     $                   U,
     $                   LDU, WORK( WSTART ), INFO )
         ELSE IF( ICOMPQ.EQ.1 ) THEN
            IU = 1
            IVT = IU + N
            CALL DLASET( 'A', N, N, ZERO, ONE,
     $                   Q( IU+( QSTART-1 )*N ),
     $                   N )
            CALL DLASET( 'A', N, N, ZERO, ONE,
     $                   Q( IVT+( QSTART-1 )*N ),
     $                   N )
            CALL DLASDQ( 'U', 0, N, N, N, 0, D, E,
     $                   Q( IVT+( QSTART-1 )*N ), N,
     $                   Q( IU+( QSTART-1 )*N ), N,
     $                   Q( IU+( QSTART-1 )*N ), N, WORK( WSTART ),
     $                   INFO )
         END IF
         GO TO 40
      END IF
*
      IF( ICOMPQ.EQ.2 ) THEN
         CALL DLASET( 'A', N, N, ZERO, ONE, U, LDU )
         CALL DLASET( 'A', N, N, ZERO, ONE, VT, LDVT )
      END IF
*
*     Scale.
*
      ORGNRM = DLANST( 'M', N, D, E )
      IF( ORGNRM.EQ.ZERO )
     $   RETURN
      CALL DLASCL( 'G', 0, 0, ORGNRM, ONE, N, 1, D, N, IERR )
      CALL DLASCL( 'G', 0, 0, ORGNRM, ONE, NM1, 1, E, NM1, IERR )
*
      IF( ICOMPQ.EQ.2 ) THEN
*
*        Split B into blocks for which divide and conquer finds small
*        singular values accurately, by zero-shift QR sweeps if needed.
*        WORK has no space for their rotations next to the workspace of
*        DLASD0. So keep a copy of B, behind the rotations from above, to
*        compute them again. How B is split is kept behind the copy.
*
         ICOPY = 2*N - 1
         ISPLIT = ICOPY + 2*N - 1
         IW = ISPLIT + 4*N
         CALL DCOPY( N, D, 1, WORK( ICOPY ), 1 )
         CALL DCOPY( NM1, E, 1, WORK( ICOPY+N ), 1 )
         CALL DLASET( 'A', N, 4, ZERO, ZERO, WORK( ISPLIT ), N )
         WORK( ISPLIT+2*N-1 ) = ONE
         IF( ABS( D( 1 ) ).LT.ABS( D( N ) ) )
     $      WORK( ISPLIT+2*N-1 ) = -ONE
*
*        The rotations of all sweeps must fit into WORK, and their
*        indices into an INTEGER.
*
         MAXSWP = MIN( ( 3*N-4 ) / 8, HUGE( N ) / N / 8 - 1 )
         NSWP = 0
   12    CONTINUE
         CALL DLASDZ( 'S', NSWP+1, SMLSIZ, N, D, E, WORK( ISPLIT ),
     $                WORK( IW ), DONE )
         IF( .NOT.DONE .AND. NSWP.LT.MAXSWP ) THEN
            NSWP = NSWP + 1
            CALL DLASDZ( 'Q', NSWP, SMLSIZ, N, D, E, WORK( ISPLIT ),
     $                   WORK( IW ), DONE )
            GO TO 12
         END IF
*
*        If B as a whole can be left to DLASD0, do this below.
*
         IF( DONE .AND. DASUM( NM1, WORK( ISPLIT ), 1 ).EQ.ZERO )
     $      GO TO 19
*
*        Where the rotations of the sweeps fill in U and VT, a tiny
*        number in place of zero avoids slow arithmetic with denormals.
*        U and VT stay exactly zero between blocks that were separate
*        before the first sweep.
*
         P = SQRT( DLAMCH( 'Safe minimum' ) )
         START = 1
         DO 13 I = 1, N
            IF( I.LT.N .AND. WORK( ISPLIT+I-1 ).NE.ONE )
     $         GO TO 13
            NSIZE = I - START + 1
            IF( WORK( ISPLIT+3*N+I-1 ).NE.ONE ) THEN
               CALL DLASET( 'A', NSIZE, NSIZE, P, ONE,
     $                      U( START, START ), LDU )
               CALL DLASET( 'A', NSIZE, NSIZE, P, ONE,
     $                      VT( START, START ), LDVT )
            END IF
            START = I + 1
   13    CONTINUE
*
*        Solve each block, scaled by its own norm. Use DLASDQ for a small
*        one and for one that the sweeps did not separate.
*
         START = 1
         DO 14 I = 1, N
            IF( I.LT.N .AND. WORK( ISPLIT+I-1 ).EQ.ZERO )
     $         GO TO 14
            NSIZE = I - START + 1
            IF( NSIZE.EQ.1 ) THEN
               U( I, I ) = SIGN( ONE, D( I ) )
               D( I ) = ABS( D( I ) )
            ELSE
               P = DLANST( 'M', NSIZE, D( START ), E( START ) )
               CALL DLASCL( 'G', 0, 0, P, ONE, NSIZE, 1, D( START ),
     $                      NSIZE, IERR )
               CALL DLASCL( 'G', 0, 0, P, ONE, NSIZE-1, 1, E( START ),
     $                      NSIZE-1, IERR )
               IF( NSIZE.LE.SMLSIZ .OR.
     $             WORK( ISPLIT+3*N+I-1 ).EQ.ZERO ) THEN
                  CALL DLASDQ( 'U', 0, NSIZE, NSIZE, NSIZE, 0,
     $                         D( START ), E( START ),
     $                         VT( START, START ), LDVT,
     $                         U( START, START ), LDU,
     $                         U( START, START ), LDU,
     $                         WORK( IW ), INFO )
               ELSE
*
*                 This is never B as a whole. So WORK is large enough.
*
                  CALL DLASD0( NSIZE, 0, D( START ), E( START ),
     $                         U( START, START ), LDU,
     $                         VT( START, START ), LDVT, SMLSIZ, IWORK,
     $                         WORK( IW ), INFO )
               END IF
               IF( INFO.NE.0 )
     $            RETURN
               CALL DLASCL( 'G', 0, 0, ONE, P, NSIZE, 1, D( START ),
     $                      NSIZE, IERR )
            END IF
            START = I + 1
   14    CONTINUE
*
*        Compute the rotations of the sweeps again and apply them to the
*        parts of U and VT that belong to a block before the first sweep.
*
         IF( NSWP.GT.0 ) THEN
            DO 15 J = 1, NSWP
               CALL DLASDZ( 'Q', J, SMLSIZ, N, WORK( ICOPY ),
     $                      WORK( ICOPY+N ), WORK( ISPLIT ),
     $                      WORK( IW+8*N*( J-1 ) ), DONE )
   15       CONTINUE
            START = 1
            DO 18 I = 1, N
               IF( I.LT.N .AND. WORK( ISPLIT+I-1 ).NE.ONE )
     $            GO TO 18
               NSIZE = I - START + 1
               IF( WORK( ISPLIT+3*N+I-1 ).NE.ONE ) THEN
                  DO 17 L = START, I, NB
                     K = MIN( NB, I-L+1 )
                     DO 16 J = NSWP, 1, -1
                        II = IW + 8*N*( J-1 ) + START - 1
                        CALL DLASR( 'L', 'V', 'B', NSIZE, K,
     $                              WORK( II ), WORK( II+N ),
     $                              U( START, L ), LDU )
                        CALL DLASR( 'L', 'V', 'F', NSIZE, K,
     $                              WORK( II+4*N ), WORK( II+5*N ),
     $                              U( START, L ), LDU )
                        CALL DLASR( 'R', 'V', 'B', K, NSIZE,
     $                              WORK( II+2*N ), WORK( II+3*N ),
     $                              VT( L, START ), LDVT )
                        CALL DLASR( 'R', 'V', 'F', K, NSIZE,
     $                              WORK( II+6*N ), WORK( II+7*N ),
     $                              VT( L, START ), LDVT )
   16                CONTINUE
   17             CONTINUE
               END IF
               START = I + 1
   18       CONTINUE
         END IF
         GO TO 35
      END IF
   19 CONTINUE
*
      EPS = (0.9D+0)*DLAMCH( 'Epsilon' )
*
      MLVL = INT( LOG( DBLE( N ) / DBLE( SMLSIZ+1 ) ) / LOG( TWO ) ) + 1
      SMLSZP = SMLSIZ + 1
*
      IF( ICOMPQ.EQ.1 ) THEN
         IU = 1
         IVT = 1 + SMLSIZ
         DIFL = IVT + SMLSZP
         DIFR = DIFL + MLVL
         Z = DIFR + MLVL*2
         IC = Z + MLVL
         IS = IC + 1
         POLES = IS + 1
         GIVNUM = POLES + 2*MLVL
*
         K = 1
         GIVPTR = 2
         PERM = 3
         GIVCOL = PERM + MLVL
      END IF
*
      DO 20 I = 1, N
         IF( ABS( D( I ) ).LT.EPS ) THEN
            D( I ) = SIGN( EPS, D( I ) )
         END IF
   20 CONTINUE
*
      START = 1
      SQRE = 0
*
      DO 30 I = 1, NM1
         IF( ( ABS( E( I ) ).LT.EPS ) .OR. ( I.EQ.NM1 ) ) THEN
*
*           Subproblem found. First determine its size and then
*           apply divide and conquer on it.
*
            IF( I.LT.NM1 ) THEN
*
*              A subproblem with E(I) small for I < NM1.
*
               NSIZE = I - START + 1
            ELSE IF( ABS( E( I ) ).GE.EPS ) THEN
*
*              A subproblem with E(NM1) not too small but I = NM1.
*
               NSIZE = N - START + 1
            ELSE
*
*              A subproblem with E(NM1) small. This implies an
*              1-by-1 subproblem at D(N). Solve this 1-by-1 problem
*              first.
*
               NSIZE = I - START + 1
               IF( ICOMPQ.EQ.2 ) THEN
                  U( N, N ) = SIGN( ONE, D( N ) )
                  VT( N, N ) = ONE
               ELSE IF( ICOMPQ.EQ.1 ) THEN
                  Q( N+( QSTART-1 )*N ) = SIGN( ONE, D( N ) )
                  Q( N+( SMLSIZ+QSTART-1 )*N ) = ONE
               END IF
               D( N ) = ABS( D( N ) )
            END IF
            IF( ICOMPQ.EQ.2 ) THEN
               CALL DLASD0( NSIZE, SQRE, D( START ), E( START ),
     $                      U( START, START ), LDU, VT( START, START ),
     $                      LDVT, SMLSIZ, IWORK, WORK( WSTART ), INFO )
            ELSE
               CALL DLASDA( ICOMPQ, SMLSIZ, NSIZE, SQRE, D( START ),
     $                      E( START ), Q( START+( IU+QSTART-2 )*N ), N,
     $                      Q( START+( IVT+QSTART-2 )*N ),
     $                      IQ( START+K*N ), Q( START+( DIFL+QSTART-2 )*
     $                      N ), Q( START+( DIFR+QSTART-2 )*N ),
     $                      Q( START+( Z+QSTART-2 )*N ),
     $                      Q( START+( POLES+QSTART-2 )*N ),
     $                      IQ( START+GIVPTR*N ), IQ( START+GIVCOL*N ),
     $                      N, IQ( START+PERM*N ),
     $                      Q( START+( GIVNUM+QSTART-2 )*N ),
     $                      Q( START+( IC+QSTART-2 )*N ),
     $                      Q( START+( IS+QSTART-2 )*N ),
     $                      WORK( WSTART ), IWORK, INFO )
            END IF
            IF( INFO.NE.0 ) THEN
               RETURN
            END IF
            START = I + 1
         END IF
   30 CONTINUE
*
*     Unscale
*
   35 CONTINUE
      CALL DLASCL( 'G', 0, 0, ONE, ORGNRM, N, 1, D, N, IERR )
   40 CONTINUE
*
*     Use Selection Sort to minimize swaps of singular vectors
*
      DO 60 II = 2, N
         I = II - 1
         KK = I
         P = D( I )
         DO 50 J = II, N
            IF( D( J ).GT.P ) THEN
               KK = J
               P = D( J )
            END IF
   50    CONTINUE
         IF( KK.NE.I ) THEN
            D( KK ) = D( I )
            D( I ) = P
            IF( ICOMPQ.EQ.1 ) THEN
               IQ( I ) = KK
            ELSE IF( ICOMPQ.EQ.2 ) THEN
               CALL DSWAP( N, U( 1, I ), 1, U( 1, KK ), 1 )
               CALL DSWAP( N, VT( I, 1 ), LDVT, VT( KK, 1 ), LDVT )
            END IF
         ELSE IF( ICOMPQ.EQ.1 ) THEN
            IQ( I ) = I
         END IF
   60 CONTINUE
*
*     If ICOMPQ = 1, use IQ(N,1) as the indicator for UPLO
*
      IF( ICOMPQ.EQ.1 ) THEN
         IF( IUPLO.EQ.1 ) THEN
            IQ( N ) = 1
         ELSE
            IQ( N ) = 0
         END IF
      END IF
*
*     If B is lower bidiagonal, update U by those Givens rotations
*     which rotated B to be upper bidiagonal
*
      IF( ( IUPLO.EQ.2 ) .AND. ( ICOMPQ.EQ.2 ) )
     $   CALL DLASR( 'L', 'V', 'B', N, N, WORK( 1 ), WORK( N ), U,
     $               LDU )
*
      RETURN
*
*     End of DBDSDC
*
      END
