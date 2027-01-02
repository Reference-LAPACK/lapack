*> \brief \b ZTGEVC3
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ZTGEVC3 computes some or all of the right and/or left eigenvectors of
*> a pair of complex matrices (S,P), where S is a quasi-triangular (real)
*> or upper triangular (complex) matrix and P is upper triangular, using
*> a blocked Level-3 BLAS algorithm.
*>
*> Matrix pairs of this type are produced by the generalized Schur
*> factorization of a matrix pair (A,B):
*>    A = Q*S*Z**H,  B = Q*P*Z**H
*> as computed by ZGGHRD/ZGGHD3 + ZHGEQZ/ZLAQZ0.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] SIDE
*> \verbatim
*>          SIDE is CHARACTER*1
*>          = 'R': compute right eigenvectors only;
*>          = 'L': compute left eigenvectors only;
*>          = 'B': compute both right and left eigenvectors.
*> \endverbatim
*>
*> \param[in] HOWMNY
*> \verbatim
*>          HOWMNY is CHARACTER*1
*>          = 'A': compute all right and/or left eigenvectors;
*>          = 'B': compute all right and/or left eigenvectors,
*>                 backtransformed by the matrices in VR and/or VL;
*>          = 'S': compute selected right and/or left eigenvectors,
*>                 specified by the logical array SELECT.
*> \endverbatim
*>
*> \param[in] SELECT
*> \verbatim
*>          SELECT is LOGICAL array, dimension (N)
*>          If HOWMNY='S', SELECT specifies the eigenvectors to be
*>          computed. Not referenced if HOWMNY = 'A' or 'B'.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrices S and P.  N >= 0.
*> \endverbatim
*>
*> \param[in] S
*> \verbatim
*>          S is COMPLEX*16 array, dimension (LDS,N)
*>          On entry, the upper triangular matrix S.
*> \endverbatim
*>
*> \param[in] LDS
*> \verbatim
*>          LDS is INTEGER
*>          The leading dimension of array S.  LDS >= max(1,N).
*> \endverbatim
*>
*> \param[in] P
*> \verbatim
*>          P is COMPLEX*16 array, dimension (LDP,N)
*>          On entry, the upper triangular matrix P.
*> \endverbatim
*>
*> \param[in] LDP
*> \verbatim
*>          LDP is INTEGER
*>          The leading dimension of array P.  LDP >= max(1,N).
*> \endverbatim
*>
*> \param[in] ALPHA
*> \verbatim
*>          ALPHA is COMPLEX*16 array, dimension (N)
*>          The numerator ALPHA(j) of the j-th generalized eigenvalue.
*> \endverbatim
*>
*> \param[in] BETA
*> \verbatim
*>          BETA is COMPLEX*16 array, dimension (N)
*>          The denominator BETA(j) of the j-th generalized eigenvalue.
*> \endverbatim
*>
*> \param[in,out] VL
*> \verbatim
*>          VL is COMPLEX*16 array, dimension (LDVL,MM)
*>          On entry, if SIDE = 'L' or 'B' and HOWMNY = 'B', VL must
*>          contain an N-by-N matrix Q (usually the orthogonal/unitary
*>          matrix Q of left Schur vectors).
*>          On exit, if SIDE = 'L' or 'B', VL contains the left
*>          eigenvectors (backtransformed if HOWMNY = 'B').
*>          Not referenced if SIDE = 'R'.
*> \endverbatim
*>
*> \param[in] LDVL
*> \verbatim
*>          LDVL is INTEGER
*>          The leading dimension of array VL.
*>          LDVL >= 1, and if SIDE = 'L' or 'B', LDVL >= N.
*> \endverbatim
*>
*> \param[in,out] VR
*> \verbatim
*>          VR is COMPLEX*16 array, dimension (LDVR,MM)
*>          On entry, if SIDE = 'R' or 'B' and HOWMNY = 'B', VR must
*>          contain an N-by-N matrix Z (usually the orthogonal/unitary
*>          matrix Z of right Schur vectors).
*>          On exit, if SIDE = 'R' or 'B', VR contains the right
*>          eigenvectors (backtransformed if HOWMNY = 'B').
*>          Not referenced if SIDE = 'L'.
*> \endverbatim
*>
*> \param[in] LDVR
*> \verbatim
*>          LDVR is INTEGER
*>          The leading dimension of array VR.
*>          LDVR >= 1, and if SIDE = 'R' or 'B', LDVR >= N.
*> \endverbatim
*>
*> \param[in] MM
*> \verbatim
*>          MM is INTEGER
*>          The number of columns in the arrays VL and/or VR. MM >= M.
*> \endverbatim
*>
*> \param[out] M
*> \verbatim
*>          M is INTEGER
*>          The number of columns in the arrays VL and/or VR actually
*>          used to store the eigenvectors.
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
*>          If LWORK = -1, then a workspace query is assumed; the routine
*>          only calculates the optimal size of the WORK array, returns
*>          this value as the first entry of the WORK array, and no error
*>          message related to LWORK is issued by XERBLA.
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0:  successful exit.
*>          < 0:  if INFO = -i, the i-th argument had an illegal value.
*> \endverbatim
*
*  Authors:
*  ========
*
*> \author Vincent Lovero
*
*> \ingroup tgevc3
*
*  =====================================================================
      SUBROUTINE ZTGEVC3(SIDE, HOWMNY, SELECT, N, S, LDS, P, LDP,
     $                   ALPHA, BETA, VL, LDVL, VR, LDVR, MM, M, WORK,
     $                   LWORK, INFO)
      IMPLICIT NONE
      CHARACTER SIDE, HOWMNY
      INTEGER N, LDS, LDP, LDVL, LDVR, MM, M, LWORK, INFO
      LOGICAL SELECT(*)
      COMPLEX*16 S(LDS, *), P(LDP, *), VL(LDVL, *), VR(LDVR, *)
      COMPLEX*16 ALPHA(*), BETA(*), WORK(*)
*
      LOGICAL COMP_R, COMP_L, DO_ALL, DO_BACK, DO_SEL
      INTEGER NUM_SEL, K_IDX, REQ_LWORK
      DOUBLE PRECISION SAFEMIN, EPS, SMLNUM, BIGNUM
      DOUBLE PRECISION ANORM, BNORM, SUM_S, SUM_P
      INTEGER COL, ROW
      DOUBLE PRECISION ASCALE, BSCALE
      INTEGER XPANEL_PTR, TEMP_PTR, WORK_LOC_PTR, TS_PTR, TP_PTR
      INTEGER COL_MAP(128)
      COMPLEX*16 ALPHA_M1, BETA_1, ALPHA_1, ONE, ZERO
      INTEGER CUR_OUT_COL, CURR_COL, I, NB, LD_X, NB_SEL, C, R
      INTEGER CURR_ROW, J, J_NB, IS_DIAG, OUT_COL, C_PACKED
      COMPLEX*16 A, B_VAL, ACOEFF, BCOEFF, XR
      DOUBLE PRECISION T, UPD_MAX, SAFELIM, SCALE_VAL, XMAX
      INTEGER TOT_ELEM, IDX, C_IDX, R_IDX
      INTEGER I_NEXT, REM_ROWS, J_NEXT, REM
      INTEGER BSIZE
*
* External functions
      DOUBLE PRECISION DLAMCH
      LOGICAL LSAME
      INTEGER IZLAPB, IZLANB
      EXTERNAL DLAMCH, LSAME, XERBLA,
     $          IZLAPB, IZLANB, ZGEMM, ZLALSR, ZLALSL
*
      BSIZE = 32
*
      COMP_R = LSAME(SIDE, 'R') .OR. LSAME(SIDE, 'B')
      COMP_L = LSAME(SIDE, 'L') .OR. LSAME(SIDE, 'B')
      DO_ALL = LSAME(HOWMNY, 'A') .OR. LSAME(HOWMNY, 'B')
      DO_BACK = LSAME(HOWMNY, 'B')
      DO_SEL = LSAME(HOWMNY, 'S')
*
      INFO = 0
      IF (.NOT. COMP_R .AND. .NOT. COMP_L) THEN
          INFO = -1
      ELSE IF (.NOT. DO_ALL .AND. .NOT. DO_SEL) THEN
          INFO = -2
      ELSE IF (N .LT. 0) THEN
          INFO = -4
      ELSE IF (LDS .LT. MAX(1, N)) THEN
          INFO = -6
      ELSE IF (LDP .LT. MAX(1, N)) THEN
          INFO = -8
      ELSE IF (LDVL .LT. 1 .OR. (COMP_L .AND. LDVL .LT. N)) THEN
          INFO = -12
      ELSE IF (LDVR .LT. 1 .OR. (COMP_R .AND. LDVR .LT. N)) THEN
          INFO = -14
      END IF
      IF (INFO .NE. 0) THEN
          CALL XERBLA('ZTGEVC3', -INFO)
          RETURN
      END IF
*
      IF (N .EQ. 0) THEN
          REQ_LWORK = 1
      ELSE
          REQ_LWORK = 2 * N * (BSIZE + 1) +
     $                4 * (BSIZE + 1) * (BSIZE + 1) +
     $                2 * (BSIZE + 1)
      END IF
*
      IF (LWORK .EQ. -1) THEN
          WORK(1) = DCMPLX(DBLE(REQ_LWORK), 0.0D0)
          INFO = 0
          RETURN
      END IF
*
      IF (N .EQ. 0) THEN
          INFO = 0
          M = 0
          RETURN
      END IF
*
      NUM_SEL = 0
      DO K_IDX = 1, N
          IF (DO_ALL .OR. (DO_SEL .AND. SELECT(K_IDX))) THEN
              NUM_SEL = NUM_SEL + 1
          END IF
      END DO
*
      M = NUM_SEL
      IF (MM .LT. NUM_SEL) THEN
          INFO = -15
          CALL XERBLA('ZTGEVC3', -INFO)
          RETURN
      END IF
*
      IF (LWORK .LT. REQ_LWORK) THEN
          DO BSIZE = BSIZE - 1, 1, -1
              REQ_LWORK = 2 * N * (BSIZE + 1) +
     $                    4 * (BSIZE + 1) * (BSIZE + 1) +
     $                    2 * (BSIZE + 1)
              IF (LWORK .GE. REQ_LWORK) EXIT
          END DO
      END IF
*
      IF (LWORK .LT. REQ_LWORK) THEN
          INFO = -18
          CALL XERBLA('ZTGEVC3', -INFO)
          RETURN
      END IF
*
      INFO = 0
*
      SAFEMIN = DLAMCH('S')
      EPS = DLAMCH('E')
      SMLNUM = SAFEMIN / EPS
      BIGNUM = 1.0D0 / SMLNUM
*
      ANORM = 0.0D0
      BNORM = 0.0D0
      DO COL = 1, N
          SUM_S = 0.0D0
          SUM_P = 0.0D0
          DO ROW = 1, COL
              SUM_S = SUM_S + ABS(S(ROW, COL))
              SUM_P = SUM_P + ABS(P(ROW, COL))
          END DO
          ANORM = MAX(ANORM, SUM_S)
          BNORM = MAX(BNORM, SUM_P)
      END DO
*
      ASCALE = 1.0D0 / MAX(ANORM, SAFEMIN)
      BSCALE = 1.0D0 / MAX(BNORM, SAFEMIN)
*
      XPANEL_PTR = 1
      TEMP_PTR = XPANEL_PTR + N * (BSIZE + 1)
      WORK_LOC_PTR = TEMP_PTR + N * (BSIZE + 1)
*
      ALPHA_M1 = DCMPLX(-1.0D0, 0.0D0)
      BETA_1 = DCMPLX(1.0D0, 0.0D0)
      ALPHA_1 = DCMPLX(1.0D0, 0.0D0)
      ONE = DCMPLX(1.0D0, 0.0D0)
      ZERO = DCMPLX(0.0D0, 0.0D0)
*
      IF (COMP_R .AND. LDVR .GT. 0) THEN
          CUR_OUT_COL = NUM_SEL
          CURR_COL = N
*
          DO WHILE (CURR_COL .GT. 0)
              I = IZLAPB(CURR_COL, BSIZE)
              NB = CURR_COL - I + 1
              LD_X = CURR_COL
*
              NB_SEL = 0
              DO C = 1, NB
                  IF (DO_ALL .OR. (DO_SEL .AND. SELECT(I + C - 1))) THEN
                      NB_SEL = NB_SEL + 1
                      COL_MAP(C) = NB_SEL
                  ELSE
                      COL_MAP(C) = 0
                  END IF
              END DO
*
              CUR_OUT_COL = CUR_OUT_COL - NB_SEL
              IF (NB_SEL .EQ. 0) THEN
                  CURR_COL = I - 1
                  CYCLE
              END IF
*
              DO C = 1, NB_SEL
                  DO R = 1, CURR_COL
                      WORK(XPANEL_PTR + R - 1 + (C - 1) * LD_X) = ZERO
                  END DO
              END DO
*
              CURR_ROW = CURR_COL
              DO WHILE (CURR_ROW .GT. 0)
                  J = IZLAPB(CURR_ROW, BSIZE)
                  J_NB = CURR_ROW - J + 1
*
                  IF (CURR_ROW .EQ. CURR_COL) THEN
                      IS_DIAG = 1
                  ELSE
                      IS_DIAG = 0
                  END IF
*
                  CALL ZLALSR(LDS, S(J, J), LDP, P(J, J), J_NB, LD_X,
     $                        WORK(XPANEL_PTR + J - 1),
     $                        WORK(XPANEL_PTR), LD_X, NB,
     $                        ALPHA(I), BETA(I), IS_DIAG,
     $                        WORK(WORK_LOC_PTR), ASCALE, BSCALE,
     $                        SAFEMIN, BIGNUM, COL_MAP, NB_SEL)
*
                  IF (J .GT. 1) THEN
                      TS_PTR = WORK_LOC_PTR
                      TP_PTR = WORK_LOC_PTR + J_NB * NB_SEL
*
                      DO C = 1, NB
                          C_PACKED = COL_MAP(C)
                          IF (C_PACKED .GT. 0) THEN
                              A = ALPHA(I + C - 1)
                              B_VAL = BETA(I + C - 1)
                              T = 1.0D0 / MAX(ABS(A) * ASCALE,
     $                                        ABS(B_VAL) * BSCALE,
     $                                        SAFEMIN)
                              ACOEFF = (B_VAL *
     $                                 DCMPLX(T * BSCALE, 0.0D0)) *
     $                                 DCMPLX(ASCALE, 0.0D0)
                              BCOEFF = (A *
     $                                 DCMPLX(T * ASCALE, 0.0D0)) *
     $                                 DCMPLX(BSCALE, 0.0D0)
*
                              IF (ABS(B_VAL) .LE. SAFEMIN .AND.
     $                            ABS(A) .GT. SAFEMIN) THEN
                                  ACOEFF = ZERO
                                  BCOEFF = ONE
                              END IF
*
                              DO R = 1, J_NB
                                  XR = WORK(XPANEL_PTR + J + R - 2 +
     $                                      (C_PACKED - 1) * LD_X)
                                  WORK(TS_PTR + R - 1 +
     $                                 (C_PACKED - 1) * J_NB) =
     $                                 ACOEFF * XR
                                  WORK(TP_PTR + R - 1 +
     $                                 (C_PACKED - 1) * J_NB) =
     $                                 BCOEFF * XR
                              END DO
                          END IF
                      END DO
*
                      UPD_MAX = 0.0D0
                      TOT_ELEM = J_NB * NB_SEL
                      DO IDX = 1, TOT_ELEM
                          UPD_MAX = MAX(UPD_MAX,
     $                      ABS(DBLE(WORK(TS_PTR + IDX - 1))) +
     $                      ABS(DIMAG(WORK(TS_PTR + IDX - 1))),
     $                      ABS(DBLE(WORK(TP_PTR + IDX - 1))) +
     $                      ABS(DIMAG(WORK(TP_PTR + IDX - 1))))
                      END DO
*
                      SAFELIM = BIGNUM / DBLE(MAX(1, NB_SEL))
*
                      IF (UPD_MAX .GT. SAFELIM) THEN
                          SCALE_VAL = SAFELIM / UPD_MAX
                          DO IDX = 1, TOT_ELEM
                              WORK(TS_PTR + IDX - 1) =
     $                          WORK(TS_PTR + IDX - 1) *
     $                          DCMPLX(SCALE_VAL, 0.0D0)
                              WORK(TP_PTR + IDX - 1) =
     $                          WORK(TP_PTR + IDX - 1) *
     $                          DCMPLX(SCALE_VAL, 0.0D0)
                          END DO
                          DO C_IDX = 1, NB_SEL
                              DO R_IDX = 1, LD_X
                                  WORK(XPANEL_PTR + R_IDX - 1 +
     $                                 (C_IDX - 1) * LD_X) =
     $                              WORK(XPANEL_PTR + R_IDX - 1 +
     $                              (C_IDX - 1) * LD_X) *
     $                              DCMPLX(SCALE_VAL, 0.0D0)
                              END DO
                          END DO
                      END IF
*
                      CALL ZGEMM('N', 'N', J - 1, NB_SEL, J_NB,
     $                           ALPHA_M1, S(1, J), LDS,
     $                           WORK(TS_PTR), J_NB, BETA_1,
     $                           WORK(XPANEL_PTR), LD_X)
                      CALL ZGEMM('N', 'N', J - 1, NB_SEL, J_NB,
     $                           ALPHA_1, P(1, J), LDP,
     $                           WORK(TP_PTR), J_NB, BETA_1,
     $                           WORK(XPANEL_PTR), LD_X)
                  END IF
*
                  CURR_ROW = J - 1
              END DO
*
              IF (DO_BACK) THEN
                  CALL ZGEMM('N', 'N', N, NB_SEL, CURR_COL, ONE,
     $                       VR, LDVR, WORK(XPANEL_PTR), LD_X, ZERO,
     $                       WORK(TEMP_PTR), N)
                  DO C = 1, NB_SEL
                      OUT_COL = CUR_OUT_COL + C
                      DO R = 1, N
                          VR(R, OUT_COL) = WORK(TEMP_PTR + R - 1 +
     $                                          (C - 1) * N)
                      END DO
                  END DO
              ELSE
                  DO C = 1, NB_SEL
                      OUT_COL = CUR_OUT_COL + C
                      DO R = 1, CURR_COL
                          VR(R, OUT_COL) = WORK(XPANEL_PTR + R - 1 +
     $                                          (C - 1) * LD_X)
                      END DO
                      DO R = CURR_COL + 1, N
                          VR(R, OUT_COL) = ZERO
                      END DO
                  END DO
              END IF
*
* 5. scale eigenvectors
              DO C = 1, NB_SEL
                  OUT_COL = CUR_OUT_COL + C
                  XMAX = 0.0D0
                  DO R = 1, N
                      XMAX = MAX(XMAX, ABS(DBLE(VR(R, OUT_COL))) +
     $                                 ABS(DIMAG(VR(R, OUT_COL))))
                  END DO
                  IF (XMAX .GT. SAFEMIN) THEN
                      SCALE_VAL = 1.0D0 / XMAX
                      DO R = 1, N
                          VR(R, OUT_COL) = VR(R, OUT_COL) *
     $                                     DCMPLX(SCALE_VAL, 0.0D0)
                      END DO
                  END IF
              END DO
*
              CURR_COL = I - 1
          END DO
      END IF
*
      IF (COMP_L .AND. LDVL .GT. 0) THEN
          CUR_OUT_COL = 0
          CURR_COL = 1
*
          DO WHILE (CURR_COL .LE. N)
              I_NEXT = IZLANB(N, CURR_COL, BSIZE)
              NB = I_NEXT - CURR_COL + 1
              I = CURR_COL
              REM_ROWS = N - I + 1
              LD_X = REM_ROWS
*
              NB_SEL = 0
              DO C = 1, NB
                  IF (DO_ALL .OR. (DO_SEL .AND. SELECT(I + C - 1))) THEN
                      NB_SEL = NB_SEL + 1
                      COL_MAP(C) = NB_SEL
                  ELSE
                      COL_MAP(C) = 0
                  END IF
              END DO
*
              IF (NB_SEL .EQ. 0) THEN
                  CURR_COL = I_NEXT + 1
                  CYCLE
              END IF
*
              DO C = 1, NB_SEL
                  DO R = 1, REM_ROWS
                      WORK(XPANEL_PTR + R - 1 + (C - 1) * LD_X) = ZERO
                  END DO
              END DO
*
              CURR_ROW = I
              DO WHILE (CURR_ROW .LE. N)
                  J_NEXT = IZLANB(N, CURR_ROW, BSIZE)
                  J_NB = J_NEXT - CURR_ROW + 1
*
                  IF (CURR_ROW .EQ. I) THEN
                      IS_DIAG = 1
                  ELSE
                      IS_DIAG = 0
                  END IF
*
                  CALL ZLALSL(LDS, S(CURR_ROW, CURR_ROW), LDP,
     $                        P(CURR_ROW, CURR_ROW), J_NB, LD_X,
     $                        WORK(XPANEL_PTR + CURR_ROW - I),
     $                        WORK(XPANEL_PTR), LD_X, NB,
     $                        ALPHA(I), BETA(I), IS_DIAG,
     $                        WORK(WORK_LOC_PTR), ASCALE, BSCALE,
     $                        SAFEMIN, BIGNUM, COL_MAP, NB_SEL)
*
                  IF (J_NEXT .LT. N) THEN
                      TS_PTR = WORK_LOC_PTR
                      TP_PTR = WORK_LOC_PTR + J_NB * NB_SEL
*
                      DO C = 1, NB
                          C_PACKED = COL_MAP(C)
                          IF (C_PACKED .GT. 0) THEN
                              A = ALPHA(I + C - 1)
                              B_VAL = BETA(I + C - 1)
                              T = 1.0D0 / MAX(ABS(A) * ASCALE,
     $                                        ABS(B_VAL) * BSCALE,
     $                                        SAFEMIN)
                              ACOEFF = (B_VAL *
     $                                 DCMPLX(T * BSCALE, 0.0D0)) *
     $                                 DCMPLX(ASCALE, 0.0D0)
                              BCOEFF = (A *
     $                                 DCMPLX(T * ASCALE, 0.0D0)) *
     $                                 DCMPLX(BSCALE, 0.0D0)
*
                              IF (ABS(B_VAL) .LE. SAFEMIN .AND.
     $                            ABS(A) .GT. SAFEMIN) THEN
                                  ACOEFF = ZERO
                                  BCOEFF = ONE
                              END IF
*
                              DO R = 1, J_NB
                                  XR = WORK(XPANEL_PTR + CURR_ROW - I +
     $                                      R - 1 +
     $                                      (C_PACKED - 1) * LD_X)
                                  WORK(TS_PTR + R - 1 +
     $                                 (C_PACKED - 1) * J_NB) =
     $                                 DCONJG(ACOEFF) * XR
                                  WORK(TP_PTR + R - 1 +
     $                                 (C_PACKED - 1) * J_NB) =
     $                                 DCONJG(BCOEFF) * XR
                              END DO
                          END IF
                      END DO
*
                      REM = N - J_NEXT
                      UPD_MAX = 0.0D0
                      TOT_ELEM = J_NB * NB_SEL
                      DO IDX = 1, TOT_ELEM
                          UPD_MAX = MAX(UPD_MAX,
     $                      ABS(DBLE(WORK(TS_PTR + IDX - 1))) +
     $                      ABS(DIMAG(WORK(TS_PTR + IDX - 1))),
     $                      ABS(DBLE(WORK(TP_PTR + IDX - 1))) +
     $                      ABS(DIMAG(WORK(TP_PTR + IDX - 1))))
                      END DO
*
                      SAFELIM = BIGNUM / DBLE(MAX(1, NB_SEL))
*
                      IF (UPD_MAX .GT. SAFELIM) THEN
                          SCALE_VAL = SAFELIM / UPD_MAX
                          DO IDX = 1, TOT_ELEM
                              WORK(TS_PTR + IDX - 1) =
     $                          WORK(TS_PTR + IDX - 1) *
     $                          DCMPLX(SCALE_VAL, 0.0D0)
                              WORK(TP_PTR + IDX - 1) =
     $                          WORK(TP_PTR + IDX - 1) *
     $                          DCMPLX(SCALE_VAL, 0.0D0)
                          END DO
                          DO C_IDX = 1, NB_SEL
                              DO R_IDX = 1, LD_X
                                  WORK(XPANEL_PTR + R_IDX - 1 +
     $                                 (C_IDX - 1) * LD_X) =
     $                              WORK(XPANEL_PTR + R_IDX - 1 +
     $                              (C_IDX - 1) * LD_X) *
     $                              DCMPLX(SCALE_VAL, 0.0D0)
                              END DO
                          END DO
                      END IF
*
                      CALL ZGEMM('C', 'N', REM, NB_SEL, J_NB,
     $                           ALPHA_M1, S(CURR_ROW, J_NEXT + 1), LDS,
     $                           WORK(TS_PTR), J_NB, BETA_1,
     $                           WORK(XPANEL_PTR + J_NEXT - I + 1),
     $                           LD_X)
                      CALL ZGEMM('C', 'N', REM, NB_SEL, J_NB,
     $                           ALPHA_1, P(CURR_ROW, J_NEXT + 1), LDP,
     $                           WORK(TP_PTR), J_NB, BETA_1,
     $                           WORK(XPANEL_PTR + J_NEXT - I + 1),
     $                           LD_X)
                  END IF
*
                  CURR_ROW = J_NEXT + 1
              END DO
*
              IF (DO_BACK) THEN
                  CALL ZGEMM('N', 'N', N, NB_SEL, REM_ROWS, ONE,
     $                       VL(1, I), LDVL, WORK(XPANEL_PTR), LD_X,
     $                       ZERO, WORK(TEMP_PTR), N)
                  DO C = 1, NB_SEL
                      OUT_COL = CUR_OUT_COL + C
                      DO R = 1, N
                          VL(R, OUT_COL) = WORK(TEMP_PTR + R - 1 +
     $                                          (C - 1) * N)
                      END DO
                  END DO
              ELSE
                  DO C = 1, NB_SEL
                      OUT_COL = CUR_OUT_COL + C
                      DO R = 1, I - 1
                          VL(R, OUT_COL) = ZERO
                      END DO
                      DO R = 1, REM_ROWS
                          VL(I + R - 1, OUT_COL) =
     $                      WORK(XPANEL_PTR + R - 1 + (C - 1) * LD_X)
                      END DO
                  END DO
              END IF
*
* 5. scale eigenvectors
              DO C = 1, NB_SEL
                  OUT_COL = CUR_OUT_COL + C
                  XMAX = 0.0D0
                  DO R = 1, N
                      XMAX = MAX(XMAX, ABS(DBLE(VL(R, OUT_COL))) +
     $                                 ABS(DIMAG(VL(R, OUT_COL))))
                  END DO
                  IF (XMAX .GT. SAFEMIN) THEN
                      SCALE_VAL = 1.0D0 / XMAX
                      DO R = 1, N
                          VL(R, OUT_COL) = VL(R, OUT_COL) *
     $                                     DCMPLX(SCALE_VAL, 0.0D0)
                      END DO
                  END IF
              END DO
*
              CUR_OUT_COL = CUR_OUT_COL + NB_SEL
              CURR_COL = I_NEXT + 1
          END DO
      END IF
*
      RETURN
      END SUBROUTINE ZTGEVC3
