*> \brief \b CCHKTR_MOD
*>
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> CCHKTR_MOD tests CTRSM_MOD, CTRSM_LVL2_MOD, CTRTRI_MOD and
*> CTRTI2_MOD. For nonunit A, let I be the ordered set of indices
*> of nonzero diagonal entries, and let C = A(I,I). Only the
*> principal triangular system C is to be solved; the missing
*> solution rows (SIDE='L') or columns (SIDE='R') must be zero.
*> The modified inverse is the embedding of inv(C) with zero rows
*> and columns at the missing indices. No equation involving an
*> excluded index is imposed. For unit A, all indices are retained.
*>
*> Solve tests prescribe the exact-arithmetic solution and form the
*> RHS by triangular multiplication, without a reference solve.
*> Inverse tests check both products with C against the identity,
*> without a reference inverse. Both the recursive and level-2
*> routines are checked separately. See CTRMOD_MATRIX for the types.
*> \endverbatim
*>
*> \param[in] DOTYPE
*> \verbatim
*>          DOTYPE is LOGICAL array, dimension (10).
*>          DOTYPE(i) selects matrix type i.
*> \endverbatim
*> \param[in] NM
*> \verbatim
*>          NM is INTEGER, number of entries in MVAL.
*> \endverbatim
*> \param[in] MVAL
*> \verbatim
*>          MVAL is INTEGER array, dimension (NM).
*>          Row dimensions of B, all nonnegative.
*> \endverbatim
*> \param[in] NN
*> \verbatim
*>          NN is INTEGER, number of entries in NVAL.
*> \endverbatim
*> \param[in] NVAL
*> \verbatim
*>          NVAL is INTEGER array, dimension (NN).
*>          Column dimensions of B and orders of inverse tests.
*> \endverbatim
*> \param[in] THRESH
*> \verbatim
*>          THRESH is REAL.
*>          Print a numerical test ratio if it is >= THRESH.
*>          Structural errors always fail independently of THRESH.
*> \endverbatim
*> \param[in] TSTERR
*> \verbatim
*>          TSTERR is LOGICAL, whether to test error exits.
*> \endverbatim
*> \param[in] NOUT
*> \verbatim
*>          NOUT is INTEGER, output unit number.
*> \endverbatim
*> \ingroup double_lin
*  =====================================================================
      SUBROUTINE CCHKTR_MOD( DOTYPE, NM, MVAL, NN, NVAL,
     $                       THRESH, TSTERR, NOUT )
      IMPLICIT NONE
*     .. Scalar Arguments ..
      INTEGER            NM, NN, NOUT
      LOGICAL            TSTERR
      REAL               THRESH
*     .. Array Arguments ..
      INTEGER            MVAL( * ), NVAL( * )
      LOGICAL            DOTYPE( * )
*     .. Local Scalars ..
      CHARACTER*1        DIAG, SIDE, TRANS, UPLO
      CHARACTER*3        PATH
      INTEGER            IA, ID, IM, IN, IS, IT, IU, J, M, N,
     $                   NRUN(4), NFAIL(4), NERRS, IR, IP
      REAL               RESULT(5), EPS
      COMPLEX            ALPHA
*     .. Local Arrays ..
      CHARACTER*1        DIAGS(2), SIDES(2), TRANSS(3), UPLOS(2)
      CHARACTER*16       NAMES(4)
      COMPLEX            ALPHAS(5)
*     .. External Functions ..
      REAL               SLAMCH
      EXTERNAL           SLAMCH
*     .. External Subroutines ..
      EXTERNAL           ALASUM, CERRTR_MOD, CTRMOD_SOLVE,
     $                   CTRMOD_INVERSE, CTRMOD_REPORT
*     .. Scalars in Common ..
      INTEGER            INFOT, NUNIT
      LOGICAL            OK, LERR
      CHARACTER*32       SRNAMT
      COMMON             / INFOC / INFOT, NUNIT, OK, LERR
      COMMON             / SRNAMC / SRNAMT
*     .. Data statements ..
      DATA DIAGS / 'N', 'U' /, SIDES / 'L', 'R' /,
     $     TRANSS / 'N', 'T', 'C' /, UPLOS / 'U', 'L' /
      DATA ALPHAS / (0.0E0, 0.0E0), (1.0E0, 0.0E0),
     $              (-1.0E0,1.0E0), (2.0E0, 0.25E0),
     $              (-0.25E0, 4.0E0) /
      DATA NAMES / 'CTRSM_MOD', 'CTRSM_LVL2_MOD',
     $             'CTRTRI_MOD', 'CTRTI2_MOD' /
*     .. Executable Statements ..
      PATH = 'CTM'
      EPS = SLAMCH( 'Epsilon' )
      NUNIT = NOUT
      INFOT = 0
      OK = .TRUE.
      LERR = .FALSE.
      SRNAMT = ' '
      NERRS = 0
      IF( TSTERR ) CALL CERRTR_MOD( PATH, NOUT, NERRS )
      DO IR = 1, 4
         NRUN(IR) = 0
         NFAIL(IR) = 0
      END DO
*
*     Test solves for all pairs (M,N). For unit triangular tests,
*     type 1 alone suffices: the stored diagonal is always zero.
*     IP=1 prescribes a dense solution on the retained indices;
*     IP=2 introduces zeros, including at a substitution endpoint
*     for selected right-hand sides (giving exact RHS zeros).
*     Both forms set excluded RHS entries to zero on entry, except
*     when ALPHA=0 (the RHS is then immaterial).
*
      DO IM = 1, NM
         M = MVAL(IM)
         DO IN = 1, NN
            N = NVAL(IN)
            DO IS = 1, 2
               SIDE = SIDES(IS)
               DO IU = 1, 2
                  UPLO = UPLOS(IU)
                  DO IT = 1, 3
                     TRANS = TRANSS(IT)
                     DO ID = 1, 2
                        DIAG = DIAGS(ID)
                        DO J = 1, 10
                           IF( .NOT.DOTYPE(J) ) CYCLE
                           IF( ID.EQ.2 .AND. J.NE.1 ) CYCLE
                           DO IA = 1, 5
                              ALPHA = ALPHAS(IA)
                              DO IP = 1, 2
                                 DO IR = 1, 2
                                    SRNAMT = NAMES(IR)
                                    OK = .TRUE.
                                    LERR = .FALSE.
                                    CALL CTRMOD_SOLVE( IR, SIDE,
     $                                 UPLO, TRANS, DIAG, M, N, J,
     $                                 IP, ALPHA, EPS, RESULT )
                                    IF( LERR .OR. .NOT.OK )
     $                                  RESULT(5) = 1.0E0
                                    CALL CTRMOD_REPORT( NAMES(IR),
     $                                 SIDE, UPLO, TRANS, DIAG, M, N,
     $                                 J, IP, ALPHA, THRESH, RESULT,
     $                                 NRUN(IR), NFAIL(IR), NOUT,
     $                                 PATH, SUM(NFAIL).EQ.0 )
                                 END DO
                              END DO
                           END DO
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
*
*     Test inverses once per order, rather than once per RHS size.
*
      DO IN = 1, NN
         N = NVAL(IN)
         DO IU = 1, 2
            UPLO = UPLOS(IU)
            DO ID = 1, 2
               DIAG = DIAGS(ID)
               DO J = 1, 10
                  IF( .NOT.DOTYPE(J) ) CYCLE
                  IF( ID.EQ.2 .AND. J.NE.1 ) CYCLE
                  DO IR = 3, 4
                     SRNAMT = NAMES(IR)
                     OK = .TRUE.
                     LERR = .FALSE.
                     CALL CTRMOD_INVERSE( IR, UPLO, DIAG, N, J,
     $                                    EPS, RESULT )
                     IF( LERR .OR. .NOT.OK ) RESULT(5) = 1.0E0
                     CALL CTRMOD_REPORT( NAMES(IR), '-', UPLO, '-',
     $                    DIAG, N, N, J, 0, (1.0E0,0.0E0),
     $                    THRESH, RESULT, NRUN(IR), NFAIL(IR), NOUT,
     $                    PATH, SUM(NFAIL).EQ.0 )
                  END DO
               END DO
            END DO
         END DO
      END DO
*
*     Print a summary of the results.
*
      CALL ALASUM( PATH, NOUT, SUM(NFAIL), SUM(NRUN), NERRS )
      INFOT = 0
      OK = .TRUE.
      LERR = .FALSE.
      SRNAMT = ' '
      RETURN
*
*     End of CCHKTR_MOD
*
      END
*
*  =====================================================================
*> \brief \b CTRMOD_MATRIX generates and compresses a triangular A.
*>
*> \verbatim
*> A and C are LD-by-LD arrays; IDX(1:R) lists retained indices.
*> KEEP marks retained indices. C is the nonsingular principal
*> submatrix, using the same UPLO and DIAG as A. GUARD fills unused
*> storage (including padding); a zero stored diagonal in the unit
*> case checks that it is not interpreted as a singular pivot.
*>
*> Nonunit diagonal patterns (type):
*>   1: no zeros               2: first pivot zero
*>   3: last pivot zero        4: middle pivot zero
*>   5: adjacent middle zeros  6: odd pivots zero
*>   7: even pivots zero       8: all pivots zero
*>   9: only middle pivot retained
*>  10: nonsingular matrix scaled by 2**(-40), so a small but
*>      nonzero diagonal must not be mistaken for an exact zero.
*> For small orders some patterns coincide intentionally.
*> Nonzero diagonal entries alternate in sign and vary in magnitude.
*> All stored strict triangular entries are nonzero, including
*> those touching excluded indices. Their small magnitude keeps the
*> retained systems well conditioned as the order grows.
*> \endverbatim
      SUBROUTINE CTRMOD_MATRIX( UPLO, DIAG, K, ITYPE, LD, A, C,
     $                          KEEP, IDX, R )
      IMPLICIT NONE
      CHARACTER          UPLO, DIAG
      INTEGER            K, ITYPE, LD, R, IDX(LD)
      LOGICAL            KEEP(LD)
      COMPLEX            A(LD,LD), C(LD,LD)
      INTEGER            I, J, MID
      COMPLEX            ZERO, GUARD
      PARAMETER          ( ZERO=(0.0E0,0.0E0),
     $      GUARD=(-9876.5E0,0.0E0) )
      A = GUARD
      C = GUARD
      KEEP = .FALSE.
      MID = MAX( 1, K/2 )
      R = 0
      DO I = 1, K
         KEEP(I) = .TRUE.
         IF( DIAG.EQ.'N' ) THEN
            IF( ITYPE.EQ.2 .AND. I.EQ.1 ) KEEP(I) = .FALSE.
            IF( ITYPE.EQ.3 .AND. I.EQ.K ) KEEP(I) = .FALSE.
            IF( ITYPE.EQ.4 .AND. I.EQ.(K+1)/2 )
     $          KEEP(I) = .FALSE.
            IF( ITYPE.EQ.5 .AND.
     $          (I.EQ.MID .OR. I.EQ.MID+1) ) KEEP(I) = .FALSE.
            IF( ITYPE.EQ.6 .AND. MOD(I,2).EQ.1 ) KEEP(I)=.FALSE.
            IF( ITYPE.EQ.7 .AND. MOD(I,2).EQ.0 ) KEEP(I)=.FALSE.
            IF( ITYPE.EQ.8 ) KEEP(I) = .FALSE.
            IF( ITYPE.EQ.9 .AND. I.NE.(K+1)/2 ) KEEP(I)=.FALSE.
         END IF
         IF( KEEP(I) ) THEN
            R = R + 1
            IDX(R) = I
         END IF
      END DO
      DO J = 1, K
         DO I = 1, K
            IF( I.EQ.J ) THEN
               A(I,J) = ZERO
               IF( DIAG.EQ.'N' .AND. KEEP(I) ) THEN
                  A(I,J) = CMPLX(REAL((-1)**I,KIND=4) *
     $               ( 1.0E0 + REAL(MOD(I,5),KIND=4)*0.125E0 ),
     $               REAL((-1)**I,KIND=4)
     $               * ( 1.0E0 + REAL(MOD(I,5),KIND=4)*0.125E0 ))
               END IF
            ELSE IF( (UPLO.EQ.'U' .AND. I.LT.J) .OR.
     $               (UPLO.EQ.'L' .AND. I.GT.J) ) THEN
               A(I,J) = CMPLX(REAL((-1)**(I+J)*(1+MOD(3*I+J,7)),KIND=4)
     $                  / (32.0E0*REAL(MAX(1,K),KIND=4)),
     $                  REAL((-1)**(I+J)*(1+MOD(3*I+J,7)),KIND=4) /
     $                  (32.0E0*REAL(MAX(1,K),KIND=4)))
            END IF
         END DO
      END DO
      IF( ITYPE.EQ.10 .AND. DIAG.EQ.'N' ) THEN
         DO J = 1, K
            DO I = 1, K
               IF( (UPLO.EQ.'U' .AND. I.LE.J) .OR.
     $             (UPLO.EQ.'L' .AND. I.GE.J) )
     $             A(I,J) = A(I,J)*2.0E0**(-40)
            END DO
         END DO
      END IF
      DO J = 1, R
         DO I = 1, R
            C(I,J) = A(IDX(I),IDX(J))
         END DO
      END DO
      END
*
*  =====================================================================
*> \brief \b CTRMOD_SOLVE checks one solve with a known solution.
*>
*> \verbatim
*> IR selects CTRSM_MOD (1) or CTRSM_LVL2_MOD (2). All other
*> arguments except EPS and RESULT describe the test case.
*> Arrays are padded in both dimensions. A0 and B0 are saved copies.
*> Prescribe Y on the retained indices. Use CTRMM to form the
*> reduced RHS op(C)*Y (left) or Y*op(C) (right), then embed it in
*> B with zeros at excluded indices. XREF = alpha*Y embedded in the
*> full solution. For alpha=0, use arbitrary nonzero RHS data.
*> No triangular solve or inversion is used to obtain XREF. The
*> product forming B is rounded, so the comparison is not exact.
*>
*> RESULT(1) = max abs(X-XREF) /
*>             (eps * max(1,K) * max(1,max abs(XREF))).
*> This is a scaled forward error for the well-conditioned test
*> matrices, not a condition-number-adjusted error like DGET04.
*> RESULT(2) is the maximum active residual, scaled by eps, K and
*>             max(1,max abs(C)*max abs(X),abs(alpha)*max abs(B)).
*> RESULT(3) is 1 for any nonzero excluded output (also any nonzero
*>             output when alpha=0), else 0.
*> RESULT(4) is 1 for any overwritten A or B padding, else 0.
*> RESULT(5) is set by the driver on an unexpected XERBLA call.
*> Residuals use only retained equations, with implicit unit pivots.
*> A zero-size test must leave all storage unchanged.
*> \endverbatim
      SUBROUTINE CTRMOD_SOLVE( IR, SIDE, UPLO, TRANS, DIAG,
     $                         M, N, ITYPE, IP, ALPHA, EPS, RESULT )
      IMPLICIT NONE
      CHARACTER          SIDE, UPLO, TRANS, DIAG
      INTEGER            IR, M, N, ITYPE, IP
      COMPLEX            ALPHA
      REAL               EPS, RESULT(5)
      INTEGER            I, J, K, L, R, II, JJ, MR, NC, LD, IPIV
      INTEGER            IDX(MAX(M,N)+2)
      LOGICAL            KEEP(MAX(M,N)+2), BAD, BADZERO, ACTIVE,
     $                   EFFUP, BADNUM
      COMPLEX   A(MAX(M,N)+2,MAX(M,N)+2),
     $                   A0(MAX(M,N)+2,MAX(M,N)+2),
     $                   B(MAX(M,N)+2,MAX(M,N)+2),
     $                   B0(MAX(M,N)+2,MAX(M,N)+2),
     $                   C(MAX(M,N)+2,MAX(M,N)+2),
     $                   BR(MAX(M,N)+2,MAX(M,N)+2),
     $                   XREF(MAX(M,N)+2,MAX(M,N)+2)
      REAL               ERR, RES, MAG, OVFL, RN, BN, XN, AN,
     $                   SZERO
      COMPLEX            T, V, CZERO, ONE, GUARD
      PARAMETER          ( CZERO=(0.0E0,0.0E0), ONE=(1.0E0,0.0E0),
     $                   GUARD=(-9876.5E0,5678.9E0) )
      PARAMETER          ( SZERO = 0.0E0)
      LOGICAL            SISNAN
      REAL               SLAMCH
      EXTERNAL           SISNAN, CLAMCH, CTRMM, CTRSM_MOD,
     $                   CTRSM_LVL2_MOD,
     $                   CTRMOD_MATRIX, CTRMOD_ENTRY
      LD = MAX(M,N)+2
      K = N
      IF( SIDE.EQ.'L' ) K = M
      CALL CTRMOD_MATRIX( UPLO, DIAG, K, ITYPE, LD, A, C,
     $                    KEEP, IDX, R )
      A0 = A
      B = GUARD
      XREF = CZERO
      BR = GUARD
      MR = M
      NC = N
      IF( SIDE.EQ.'L' ) MR = R
      IF( SIDE.EQ.'R' ) NC = R
*
*     Prescribe the unscaled exact-arithmetic solution Y in BR,
*     indexed by the compressed system. Save alpha*Y in XREF
*     before CTRMM overwrites BR with the right-hand side.
*     EFFUP describes op(C). IPIV is the first substitution pivot;
*     its equation contains only its diagonal term. Making that
*     component zero guarantees an exact active RHS zero there.
*
      EFFUP = UPLO.EQ.'U'
      IF( TRANS.NE.'N' ) EFFUP = .NOT.EFFUP
      IPIV = 1
      IF( (SIDE.EQ.'L' .AND. EFFUP) .OR.
     $    (SIDE.EQ.'R' .AND. .NOT.EFFUP) ) IPIV = R
      DO J = 1, NC
         DO I = 1, MR
            II = I
            JJ = J
            IF( SIDE.EQ.'L' ) II = IDX(I)
            IF( SIDE.EQ.'R' ) JJ = IDX(J)
            V = CMPLX(
     $      REAL((-1)**(II+JJ)*(1+MOD(II+3*JJ,11)),KIND=4)*0.125E0,
     $      REAL((-1)**(II+JJ)*(1+MOD(II+3*JJ,11)),KIND=4)*0.125E0)
            IF( IP.EQ.2 ) THEN
               IF( MOD(II+JJ,3).EQ.0 ) V = CZERO
               IF( SIDE.EQ.'L' .AND. I.EQ.IPIV .AND.
     $             MOD(J,2).EQ.1 ) V = CZERO
               IF( SIDE.EQ.'R' .AND. J.EQ.IPIV .AND.
     $             MOD(I,2).EQ.1 ) V = CZERO
            END IF
            BR(I,J) = V
            XREF(II,JJ) = ALPHA*V
         END DO
      END DO
*
*     Form the consistent reduced RHS by multiplication only.
*     CTRMM uses the original UPLO, TRANS and DIAG flags and
*     never needs a singular triangular solve. For alpha=0 use
*     arbitrary RHS values to check the required zero output,
*     including at excluded indices. Leave padding untouched.
*
      CALL CTRMM( SIDE, UPLO, TRANS, DIAG, MR, NC, ONE,
     $            C, LD, BR, LD )
      DO J = 1, N
         DO I = 1, M
            B(I,J) = CZERO
            IF( ALPHA.EQ.CZERO ) THEN
               B(I,J) = REAL((-1)**(I+J)*(1+MOD(I+3*J,11)),KIND=4)
     $         *0.25E0
            END IF
         END DO
      END DO
      IF( ALPHA.NE.CZERO ) THEN
         DO J = 1, NC
            DO I = 1, MR
               II = I
               JJ = J
               IF( SIDE.EQ.'L' ) II = IDX(I)
               IF( SIDE.EQ.'R' ) JJ = IDX(J)
               B(II,JJ) = BR(I,J)
            END DO
         END DO
      END IF
      B0 = B
      IF( IR.EQ.1 ) THEN
         CALL CTRSM_MOD( SIDE, UPLO, TRANS, DIAG, M, N, ALPHA,
     $                   A, LD, B, LD )
      ELSE
         CALL CTRSM_LVL2_MOD( SIDE, UPLO, TRANS, DIAG, M, N,
     $                        ALPHA, A, LD, B, LD )
      END IF
*
*     Test 1 and exact structural invariants. Detect nonfinite
*     output explicitly, before it can contaminate a norm.
*
      BAD = ANY( A.NE.A0 )
      BADZERO = .FALSE.
      BADNUM = .FALSE.
      OVFL = SLAMCH( 'Overflow' )
      ERR = SZERO
      RN = SZERO
      XN = SZERO
      BN = SZERO
      AN = SZERO
      DO J = 1, LD
         DO I = 1, LD
            IF( I.GT.M .OR. J.GT.N ) THEN
               IF( B(I,J).NE.B0(I,J) ) BAD = .TRUE.
            ELSE
               ACTIVE = KEEP(J)
               IF( SIDE.EQ.'L' ) ACTIVE = KEEP(I)
               IF( .NOT.ACTIVE .OR. ALPHA.EQ.CZERO ) THEN
                  IF( B(I,J).NE.CZERO ) BADZERO = .TRUE.
               END IF
               MAG = ABS(B(I,J))
               IF( SISNAN(MAG) .OR. MAG.GT.OVFL ) THEN
                  BADNUM = .TRUE.
               ELSE
                  ERR = MAX(ERR,ABS(B(I,J)-XREF(I,J)))
                  XN = MAX(XN,MAG)
               END IF
               RN = MAX(RN,ABS(XREF(I,J)))
               BN = MAX(BN,ABS(B0(I,J)))
            END IF
         END DO
      END DO
      RESULT(3) = SZERO
      RESULT(4) = SZERO
      RESULT(5) = SZERO
      IF( BADZERO ) RESULT(3) = ONE
      IF( BAD ) RESULT(4) = ONE
      IF( BADNUM ) THEN
         RESULT(1) = 1.0E0/EPS
         RESULT(2) = 1.0E0/EPS
         RETURN
      END IF
      RESULT(1) = ERR / ( EPS*REAL(MAX(1,K),KIND=4)*MAX(1.0E0,RN) )
*
*     Test 2: evaluate op(C)*X or X*op(C), without using the inverse
*     or the reference solution. Ignored rows/columns are omitted.
*
      DO J = 1, R
         DO I = 1, R
            CALL CTRMOD_ENTRY( UPLO, DIAG, TRANS, I, J, C, LD, V )
            AN = MAX(AN,ABS(V))
         END DO
      END DO
      RES = SZERO
      DO J = 1, NC
         DO I = 1, MR
            II = I
            JJ = J
            IF( SIDE.EQ.'L' ) II = IDX(I)
            IF( SIDE.EQ.'R' ) JJ = IDX(J)
            T = -ALPHA*B0(II,JJ)
            DO L = 1, R
               IF( SIDE.EQ.'L' ) THEN
                  CALL CTRMOD_ENTRY( UPLO, DIAG, TRANS, I, L,
     $                                C, LD, V )
                  T = T + V*B(IDX(L),JJ)
               ELSE
                  CALL CTRMOD_ENTRY( UPLO, DIAG, TRANS, L, J,
     $                                C, LD, V )
                  T = T + B(II,IDX(L))*V
               END IF
            END DO
            IF( SISNAN(ABS(T)) .OR. ABS(T).GT.OVFL ) BADNUM = .TRUE.
            RES = MAX(RES,ABS(T))
         END DO
      END DO
      RESULT(2) = RES / ( EPS*REAL(MAX(1,K),KIND=4)*
     $                    MAX(1.0E0,AN*XN,ABS(ALPHA)*BN) )
      IF( BADNUM ) RESULT(2) = 1.0E0/EPS
      END
*
*  =====================================================================
*> \brief \b CTRMOD_ENTRY reads a logical triangular matrix entry.
*>
*> \verbatim
*> Return op(A)(I,J), without reading the opposite triangle or
*> a stored unit diagonal.
*> \endverbatim
      SUBROUTINE CTRMOD_ENTRY( UPLO, DIAG, TRANS, I, J, A, LD, V )
      IMPLICIT NONE
      CHARACTER          UPLO, DIAG, TRANS
      INTEGER            I, J, LD, II, JJ
      COMPLEX            A(LD,LD), V
      II = I
      JJ = J
      IF( TRANS.NE.'N' ) THEN
         II = J
         JJ = I
      END IF
      V = (0.0E0,0.0E0)
      IF( II.EQ.JJ .AND. DIAG.EQ.'U' ) THEN
         V = (1.0E0,0.0E0)
      ELSE IF( (UPLO.EQ.'U' .AND. II.LE.JJ) .OR.
     $         (UPLO.EQ.'L' .AND. II.GE.JJ) ) THEN
         IF( TRANS.EQ.'C' ) THEN
            V = CONJG(A(II,JJ))
         ELSE
            V = A(II,JJ)
         END IF
      END IF
      END
*
*  =====================================================================
*> \brief \b CTRMOD_INVERSE checks one modified triangular inverse.
*>
*> \verbatim
*> IR=3 tests CTRTRI_MOD, IR=4 tests CTRTI2_MOD. Extract the
*> retained submatrix H of the computed modified inverse G.
*> The unit diagonal is implicit in the result. Unstored triangle
*> and padding must be unchanged, and singular rows/columns must
*> be exactly zero in the stored triangle. INFO must be zero.
*>
*> RESULT(1) = max abs(H*C-I) / SCALE (left inverse residual).
*> RESULT(2) = max abs(C*H-I) / SCALE (right inverse residual).
*> SCALE = eps*max(1,N)*max(1,max abs(C)*max abs(H)).
*> Here I is the identity of order R, the number of retained pivots.
*> These checks require neither a reference inverse nor a solve.
*> Together with the exact zeros in test 3, the identities uniquely
*> determine the modified inverse in exact arithmetic. For R=0
*> both residuals are vacuous (zero); test 3 checks the zero inverse.
*> RESULT(3) checks exact zeros; RESULT(4) checks unused storage;
*> RESULT(5) checks INFO (and the driver checks XERBLA).
*> Results 3-5 are 0 on success or 1 on failure.
*> \endverbatim
      SUBROUTINE CTRMOD_INVERSE( IR, UPLO, DIAG, N, ITYPE,
     $                           EPS, RESULT )
      IMPLICIT NONE
      CHARACTER          UPLO, DIAG
      INTEGER            IR, N, ITYPE, I, J, L, R, LD, INFO
      INTEGER            IDX(N+2)
      LOGICAL            KEEP(N+2), BAD, BADZERO, BADINFO, STORED,
     $                   BADNUM
      COMPLEX            A(N+2,N+2), A0(N+2,N+2),
     $                   C(N+2,N+2), G(N+2,N+2),
     $                   T, V, W, CZERO, ONE
      REAL               OVFL, EPS, RESULT(5), MAG, SZERO, GN, AN,
     $                   SCALE, RESL, RESR
      PARAMETER          ( CZERO=(0.0E0,0.0E0), ONE=(1.0E0,0.0E0) )
      PARAMETER          ( SZERO = 0.0E0 )
      LOGICAL            SISNAN
      REAL               SLAMCH
      EXTERNAL           SISNAN, SLAMCH, CTRMOD_MATRIX,
     $                   CTRMOD_ENTRY, CTRTRI_MOD, CTRTI2_MOD
      LD = N+2
      CALL CTRMOD_MATRIX( UPLO, DIAG, N, ITYPE, LD, A, C,
     $                    KEEP, IDX, R )
      A0 = A
      INFO = -999
      IF( IR.EQ.3 ) THEN
         CALL CTRTRI_MOD( UPLO, DIAG, N, A, LD, INFO )
      ELSE
         CALL CTRTI2_MOD( UPLO, DIAG, N, A, LD, INFO )
      END IF
      BADINFO = INFO.NE.0
      BAD = .FALSE.
      BADZERO = .FALSE.
      BADNUM = .FALSE.
      OVFL = SLAMCH( 'Overflow' )
      DO J = 1, LD
         DO I = 1, LD
            STORED = I.LE.N .AND. J.LE.N .AND.
     $          ((UPLO.EQ.'U' .AND. I.LE.J) .OR.
     $           (UPLO.EQ.'L' .AND. I.GE.J))
            IF( .NOT.STORED ) THEN
               IF( A(I,J).NE.A0(I,J) ) BAD = .TRUE.
            ELSE IF( I.EQ.J .AND. DIAG.EQ.'U' ) THEN
*              The unit diagonal is implicit; its output storage is
*              not part of the mathematical inverse. Do not compare.
            ELSE
               IF( .NOT.KEEP(I) .OR. .NOT.KEEP(J) ) THEN
                  IF( A(I,J).NE.CZERO ) BADZERO = .TRUE.
               END IF
               MAG = ABS(A(I,J))
               IF( SISNAN(MAG) .OR. MAG.GT.OVFL ) BADNUM = .TRUE.
            END IF
         END DO
      END DO
      RESULT(3) = SZERO
      RESULT(4) = SZERO
      RESULT(5) = SZERO
      IF( BADZERO ) RESULT(3) = ONE
      IF( BAD ) RESULT(4) = ONE
      IF( BADINFO ) RESULT(5) = ONE
      IF( BADNUM ) THEN
         RESULT(1) = 1.0E0/EPS
         RESULT(2) = 1.0E0/EPS
         RETURN
      END IF
*
*     Extract the retained block of the computed inverse into G
*     (called H above). Read neither unused triangle nor the
*     stored unit diagonal. C is the original retained matrix.
*
      AN = SZERO
      GN = SZERO
      G = CZERO
      DO J = 1, R
         DO I = 1, R
            CALL CTRMOD_ENTRY( UPLO, DIAG, 'N', IDX(I), IDX(J),
     $                          A, LD, V )
            G(I,J) = V
            GN = MAX(GN,ABS(V))
            CALL CTRMOD_ENTRY( UPLO, DIAG, 'N', I, J, C, LD, V )
            AN = MAX(AN,ABS(V))
         END DO
      END DO
*
*     Test 1 checks G*C-I; test 2 checks C*G-I. Accumulate the
*     two products independently with the same normalization.
*     When R=0, neither loop is entered and both ratios are zero.
*
      RESL = SZERO
      RESR = SZERO
      DO J = 1, R
         DO I = 1, R
            T = CZERO
            W = CZERO
            IF( I.EQ.J ) THEN
               T = -ONE
               W = -ONE
            END IF
            DO L = 1, R
               CALL CTRMOD_ENTRY( UPLO, DIAG, 'N', L, J,
     $                             C, LD, V )
               T = T + G(I,L)*V
               CALL CTRMOD_ENTRY( UPLO, DIAG, 'N', I, L,
     $                             C, LD, V )
               W = W + V*G(L,J)
            END DO
            ! maybe look at how other complex routines check for nans here
            IF( SISNAN(ABS(T)) .OR. ABS(T).GT.OVFL ) BADNUM = .TRUE.
            IF( SISNAN(ABS(W)) .OR. ABS(W).GT.OVFL ) BADNUM = .TRUE.
            RESL = MAX(RESL,ABS(T))
            RESR = MAX(RESR,ABS(W))
         END DO
      END DO
      SCALE = EPS*REAL(MAX(1,N),KIND=4)*MAX(1.0E0,AN*GN)
      RESULT(1) = RESL / SCALE
      RESULT(2) = RESR / SCALE
      IF( BADNUM ) THEN
         RESULT(1) = 1.0E0/EPS
         RESULT(2) = 1.0E0/EPS
      END IF
      END
*
*  =====================================================================
*> \brief \b CTRMOD_REPORT counts and reports the five test results.
*>
*> \verbatim
*> The numerical ratios are compared with THRESH using LAPACK's
*> usual >= convention. Tests 3-5 are binary and threshold independent.
*> Print the ALAHD header before the first numerical or structural
*> failure across all routines (FIRST is true if none have failed).
*> Print full case parameters for reproducibility. IP=0 denotes
*> inverse tests, for which SIDE, TRANS and ALPHA are placeholders.
*> \endverbatim
      SUBROUTINE CTRMOD_REPORT( NAME, SIDE, UPLO, TRANS, DIAG,
     $                          M, N, ITYPE, IP, ALPHA, THRESH,
     $                          RESULT, NRUN, NFAIL, NOUT,
     $                          PATH, FIRST )
      IMPLICIT NONE
      CHARACTER*(*)      NAME
      CHARACTER*3        PATH
      CHARACTER          SIDE, UPLO, TRANS, DIAG
      INTEGER            M, N, ITYPE, IP, NRUN, NFAIL, NOUT, I
      COMPLEX            ALPHA
      REAL               THRESH, RESULT(5)
      LOGICAL            FAIL, SISNAN, FIRST
      EXTERNAL           SISNAN, ALAHD
      DO I = 1, 5
         NRUN = NRUN + 1
         FAIL = RESULT(I).GE.THRESH .OR. SISNAN(RESULT(I))
         IF( I.GE.3 ) FAIL = RESULT(I).NE.0.0E0
         IF( FAIL ) THEN
            IF( FIRST .AND. NFAIL.EQ.0 )
     $         CALL ALAHD( NOUT, PATH )
            NFAIL = NFAIL + 1
            WRITE( NOUT, 9999 ) NAME, SIDE, UPLO, TRANS, DIAG,
     $                          M, N, ITYPE, IP, ALPHA, I, RESULT(I)
         END IF
      END DO
      RETURN
9999  FORMAT( 1X, A16, 1X, 4A1, ' M=', I4, ' N=', I4,
     $        ' type=', I0, ' rhs=', I1,
     $        ' alpha=(', F6.2, ',', F6.2, ')',
     $        ' test(', I1, ')=', G12.5 )
      END
