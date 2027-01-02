*> \brief \b DLAL2S
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> DLAL2S solves a lower-Hessenberg 2-column coupled system for DTGEVC3.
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
      SUBROUTINE DLAL2S(N, NRHS, A, LDA, JPIV, B, LDB, SCALE, INFO)
      IMPLICIT NONE
      INTEGER N, NRHS, LDA, LDB, INFO
      INTEGER JPIV(*)
      DOUBLE PRECISION A(LDA, *), B(LDB, *), SCALE
      INTEGER K, P, I, C
      DOUBLE PRECISION MAX_VAL, PIVOT, M1, M2, ALPHA, TMP, EPS, SAFEMIN
      DOUBLE PRECISION LOCAL_MAX, PERTURB
      DOUBLE PRECISION CNORM(128)
      CHARACTER SIDE, UPLO, TRANSA, DIAG
      DOUBLE PRECISION DLAMCH
      EXTERNAL DLAMCH, DLATRS
*
      INFO = 0
      SCALE = 1.0D0
      IF (N .EQ. 0) RETURN
*
      EPS = DLAMCH('E')
      SAFEMIN = DLAMCH('S')
      LOCAL_MAX = 0.0D0
*
      DO I = 1, N
         DO K = MAX(1, I - 2), N
            LOCAL_MAX = MAX(LOCAL_MAX, ABS(A(K, I)))
         END DO
      END DO
      PERTURB = MAX(SAFEMIN, EPS * LOCAL_MAX)
*
* 1. Forward Elimination (Process both superdiagonals)
      DO K = 1, N - 1
*
* --- Partial Pivoting ---
         P = K
         MAX_VAL = ABS(A(K, K))
*
         IF (ABS(A(K, K + 1)) .GT. MAX_VAL) THEN
            MAX_VAL = ABS(A(K, K + 1))
            P = K + 1
         END IF
         IF (K + 2 .LE. N) THEN
            IF (ABS(A(K, K + 2)) .GT. MAX_VAL) THEN
               P = K + 2
            END IF
         END IF
*
         JPIV(K) = P
*
* --- Column Swap ---
         IF (P .NE. K) THEN
            DO I = K, N
               TMP = A(I, K)
               A(I, K) = A(I, P)
               A(I, P) = TMP
            END DO
         END IF
*
* --- Zero Pivot Perturbation ---
         PIVOT = A(K, K)
         IF (ABS(PIVOT) .LT. PERTURB) THEN
            IF (PIVOT .LT. 0.0D0) THEN
               PIVOT = -PERTURB
            ELSE
               PIVOT = PERTURB
            END IF
            A(K, K) = PIVOT
         END IF
*
* --- Row Elimination ---
         M1 = A(K, K + 1) / PIVOT
         A(K, K + 1) = M1
         DO I = K + 1, N
            A(I, K + 1) = A(I, K + 1) - M1 * A(I, K)
         END DO
*
* Eliminate the second superdiagonal if it exists
         IF (K + 2 .LE. N) THEN
            M2 = A(K, K + 2) / PIVOT
            A(K, K + 2) = M2
            DO I = K + 1, N
               A(I, K + 2) = A(I, K + 2) - M2 * A(I, K)
            END DO
         END IF
      END DO
*
      IF (ABS(A(N, N)) .LT. PERTURB) THEN
         IF (A(N, N) .LT. 0.0D0) THEN
            A(N, N) = -PERTURB
         ELSE
            A(N, N) = PERTURB
         END IF
      END IF
*
* 2. Forward-substitution
      IF (NRHS .EQ. 1) THEN
         CALL DLATRS('L', 'N', 'N', 'N', N, A, LDA, B, SCALE,
     $               CNORM, INFO)
      ELSE IF (NRHS .GT. 0) THEN
         SIDE = 'L'
         UPLO = 'L'
         TRANSA = 'N'
         DIAG = 'N'
         ALPHA = 1.0D0
         CALL DTRSM(SIDE, UPLO, TRANSA, DIAG, N, NRHS, ALPHA,
     $              A, LDA, B, LDB)
      END IF
*
* 3. Backward permutation update
      DO K = N - 1, 1, -1
         M1 = A(K, K + 1)
         IF (K + 2 .LE. N) THEN
            M2 = A(K, K + 2)
         ELSE
            M2 = 0.0D0
         END IF
         P = JPIV(K)
*
         DO C = 1, NRHS
            B(K, C) = B(K, C) - M1 * B(K + 1, C)
            IF (K + 2 .LE. N) THEN
               B(K, C) = B(K, C) - M2 * B(K + 2, C)
            END IF
            IF (P .NE. K) THEN
               TMP = B(K, C)
               B(K, C) = B(P, C)
               B(P, C) = TMP
            END IF
         END DO
      END DO
*
      RETURN
      END
