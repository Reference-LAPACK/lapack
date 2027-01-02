*> \brief \b CLALSR
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> CLALSR solves a right generalized eigenvector panel block for CTGEVC3.
*> \endverbatim
*
*  Authors:
*  ========
*
*> \author Vincent Lovero
*
*> \ingroup tgevc3_aux
*
*  =====================================================================
      SUBROUTINE CLALSR(LDS, S, LDP, P, M_SIZE, LDV, RHS_LOC,
     $                  X_PANEL_BASE, PANEL_ROWS, NB, ALPHA, BETA,
     $                  IS_DIAG, WORK, ASCALE, BSCALE, SAFEMIN, BIGNUM,
     $                  COL_MAP, NB_SEL)
      IMPLICIT NONE
      INTEGER LDS, LDP, M_SIZE, LDV, PANEL_ROWS, NB, IS_DIAG, NB_SEL
      REAL ASCALE, BSCALE, SAFEMIN, BIGNUM
      COMPLEX S(LDS, *), P(LDP, *), RHS_LOC(LDV, *)
      COMPLEX X_PANEL_BASE(LDV, *)
      COMPLEX WORK(*)
      COMPLEX ALPHA(*), BETA(*)
      INTEGER COL_MAP(*)
*
      INTEGER K, CUR_M, C, R, C_SCALE, R_SCALE, C_PACKED
      INTEGER WORK_RHS_IDX
      COMPLEX A, B_VAL, ACOEFF, BCOEFF
      REAL T, RHS_MAX, SCALE_VAL
      COMPLEX ONE
      INTEGER ONE_INT
      CHARACTER SIDE, UPLO, TRANSA, DIAG
*
      INTEGER D_IDX, R_IDX_P, C_IDX, I_SOL, R_SOL
      REAL EPS, LOCAL_MAX, PERTURB, R_VAL, I_VAL, LOC_SCALE
      REAL AD, AX, S_LOC, ROW_MAX, LIMIT
      COMPLEX DIAG_VAL, XI_VAL
      REAL SLAMCH
      EXTERNAL SLAMCH
*
      LIMIT = 1.0E18
*
      ONE = CMPLX(1.0E0, 0.0E0)
      ONE_INT = 1
      SIDE = 'L'
      UPLO = 'U'
      TRANSA = 'N'
      DIAG = 'N'
*
      EPS = SLAMCH('P')
*
      DO K = 1, NB
          C_PACKED = COL_MAP(K)
* Skip non-selected eigenvalues (using 0 as unselected)
          IF (C_PACKED .GT. 0) THEN
              A = ALPHA(K)
              B_VAL = BETA(K)
              IF (IS_DIAG .EQ. 1) THEN
                  CUR_M = K - 1
              ELSE
                  CUR_M = M_SIZE
              END IF
*
              T = 1.0E0 / MAX(ABS(A) * ASCALE, ABS(B_VAL) * BSCALE,
     $                        SAFEMIN)
              ACOEFF = (B_VAL * CMPLX(T * BSCALE, 0.0E0)) *
     $                 CMPLX(ASCALE, 0.0E0)
              BCOEFF = (A * CMPLX(T * ASCALE, 0.0E0)) *
     $                 CMPLX(BSCALE, 0.0E0)
*
* Limit handling for infinite eigenvalues
              IF (ABS(B_VAL) .LE. SAFEMIN .AND.
     $            ABS(A) .GT. SAFEMIN) THEN
                  ACOEFF = CMPLX(0.0E0, 0.0E0)
                  BCOEFF = CMPLX(1.0E0, 0.0E0)
              END IF
*
              IF (IS_DIAG .EQ. 1) THEN
                  RHS_LOC(K, C_PACKED) = CMPLX(1.0E0, 0.0E0)
              END IF
*
              IF (CUR_M .GT. 0) THEN
                  DO C = 1, CUR_M
                      DO R = 1, C
                          WORK(R + (C - 1) * CUR_M) = ACOEFF * S(R, C) -
     $                                                BCOEFF * P(R, C)
                      END DO
                  END DO
*
                  WORK_RHS_IDX = CUR_M * CUR_M
                  IF (IS_DIAG .EQ. 1) THEN
                      DO R = 1, CUR_M
                          WORK(WORK_RHS_IDX + R) = -(ACOEFF * S(R, K) -
     $                                               BCOEFF * P(R, K))
                      END DO
                  ELSE
                      DO R = 1, CUR_M
                          WORK(WORK_RHS_IDX + R) = RHS_LOC(R, C_PACKED)
                      END DO
                  END IF
*
                  RHS_MAX = 0.0E0
                  DO R = 1, CUR_M
                      RHS_MAX = MAX(RHS_MAX,
     $                  ABS(REAL(WORK(WORK_RHS_IDX + R))) +
     $                  ABS(AIMAG(WORK(WORK_RHS_IDX + R))))
                  END DO
*
                  IF (RHS_MAX .GT. BIGNUM / 10.0) THEN
                      SCALE_VAL = (BIGNUM / 10.0) / RHS_MAX
                      DO C_SCALE = 1, NB_SEL
                          DO R_SCALE = 1, PANEL_ROWS
                              X_PANEL_BASE(R_SCALE, C_SCALE) =
     $                          X_PANEL_BASE(R_SCALE, C_SCALE) *
     $                          CMPLX(SCALE_VAL, 0.0E0)
                          END DO
                      END DO
                      DO R = 1, CUR_M
                          WORK(WORK_RHS_IDX + R) =
     $                      WORK(WORK_RHS_IDX + R) *
     $                      CMPLX(SCALE_VAL, 0.0E0)
                      END DO
                  END IF
*
* Perturbation check for local 1x1 or mxm generalized block
                  LOCAL_MAX = 0.0E0
                  DO C_IDX = 1, CUR_M
                      DO R_IDX_P = 1, C_IDX
                          LOCAL_MAX = MAX(LOCAL_MAX,
     $                   ABS(REAL(WORK(R_IDX_P + (C_IDX - 1)*CUR_M)))
     $                 + ABS(AIMAG(WORK(R_IDX_P + (C_IDX - 1)*CUR_M))))
                      END DO
                  END DO
                  PERTURB = MAX(SAFEMIN, EPS * LOCAL_MAX)
*
                  DO D_IDX = 1, CUR_M
                      IF (ABS(REAL(WORK(D_IDX + (D_IDX - 1)*CUR_M))) +
     $                    ABS(AIMAG(WORK(D_IDX + (D_IDX - 1)*CUR_M)))
     $                    .LT. PERTURB) THEN
                          R_VAL = REAL(WORK(D_IDX + (D_IDX - 1)*CUR_M))
                          I_VAL = AIMAG(WORK(D_IDX + (D_IDX - 1)*CUR_M))
                          IF (R_VAL .LT. 0.0E0) THEN
                              R_VAL = -PERTURB
                          ELSE
                              R_VAL = PERTURB
                          END IF
                          WORK(D_IDX + (D_IDX - 1)*CUR_M) =
     $                        CMPLX(R_VAL, I_VAL)
                      END IF
                  END DO
*
                  LOC_SCALE = 1.0E0
                  DO I_SOL = CUR_M, 1, -1
                      DIAG_VAL = WORK(I_SOL + (I_SOL - 1) * CUR_M)
                      AD = ABS(DIAG_VAL)
                      AX = ABS(REAL(WORK(WORK_RHS_IDX + I_SOL))) +
     $                     ABS(AIMAG(WORK(WORK_RHS_IDX + I_SOL)))
                      IF (AX .GT. LIMIT * AD) THEN
                          IF (AD .GT. 0.0E0) THEN
                              S_LOC = AD / AX
                          ELSE
                              S_LOC = 0.0E0
                          END IF
                          DO R_SOL = 1, CUR_M
                              WORK(WORK_RHS_IDX + R_SOL) =
     $                          WORK(WORK_RHS_IDX + R_SOL) * S_LOC
                          END DO
                          LOC_SCALE = LOC_SCALE * S_LOC
                      END IF
                      IF (AD .GT. 0.0E0) THEN
                          XI_VAL = WORK(WORK_RHS_IDX + I_SOL) / DIAG_VAL
                      ELSE
                          XI_VAL = CMPLX(0.0E0, 0.0E0)
                      END IF
                      WORK(WORK_RHS_IDX + I_SOL) = XI_VAL
                      IF (REAL(XI_VAL) .NE. 0.0E0 .OR.
     $                    AIMAG(XI_VAL) .NE. 0.0E0) THEN
                          ROW_MAX = 0.0E0
                          DO R_SOL = 1, I_SOL - 1
                              WORK(WORK_RHS_IDX + R_SOL) =
     $                          WORK(WORK_RHS_IDX + R_SOL) -
     $                          WORK(R_SOL + (I_SOL - 1) * CUR_M) *
     $                          XI_VAL
                              ROW_MAX = MAX(ROW_MAX,
     $                          ABS(REAL(WORK(WORK_RHS_IDX + R_SOL))) +
     $                          ABS(AIMAG(WORK(WORK_RHS_IDX + R_SOL))))
                          END DO
                          IF (ROW_MAX .GT. LIMIT) THEN
                              S_LOC = 1.0E0 / ROW_MAX
                              DO R_SOL = 1, CUR_M
                                  WORK(WORK_RHS_IDX + R_SOL) =
     $                              WORK(WORK_RHS_IDX + R_SOL) * S_LOC
                              END DO
                              LOC_SCALE = LOC_SCALE * S_LOC
                          END IF
                      END IF
                  END DO
                  IF (LOC_SCALE .NE. 1.0E0) THEN
                      DO R_SCALE = 1, PANEL_ROWS
                          X_PANEL_BASE(R_SCALE, C_PACKED) =
     $                      X_PANEL_BASE(R_SCALE, C_PACKED) *
     $                      CMPLX(LOC_SCALE, 0.0E0)
                      END DO
                  END IF
*
                  DO R = 1, CUR_M
                      RHS_LOC(R, C_PACKED) = WORK(WORK_RHS_IDX + R)
                  END DO
              END IF
          END IF
      END DO
      RETURN
      END SUBROUTINE CLALSR
