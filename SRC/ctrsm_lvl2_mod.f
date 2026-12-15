*> \brief \b CTRSM_LVL2_MOD solves a singular triangular system
*
*  =========== DOCUMENTATION ===========
*
* Online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*  Definition:
*  ===========
*
*       SUBROUTINE CTRSM_LVL2_MOD(SIDE,UPLO,TRANSA,DIAG,M,N,ALPHA,A,LDA,B,LDB)
*
*       .. Scalar Arguments ..
*       COMPLEX ALPHA
*       INTEGER LDA,LDB,M,N
*       CHARACTER DIAG,SIDE,TRANSA,UPLO
*       ..
*       .. Array Arguments ..
*       COMPLEX A(LDA,*),B(LDB,*)
*       ..
*
*
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> CTRSM_LVL2_MOD SOLVES ONE OF THE MATRIX EQUATIONS
*>
*>    op( A )*X = alpha*B, or X*op( A ) = alpha*B,
*>
*> where alpha is a scalar, X and B are m by n matrices, A is a unit, or
*> non-unit, upper or lower triangular matrix and op( A ) is one of
*>
*>    op( A ) = A or op( A ) = A**T.
*>
*> The matrix X is overwritten on B, and A may be singular as described
*> below:
*> This routine is a modification to trsm that allows us to solve
*> particular singular triangular systems. If a pivot in A is zero,
*> then we effectively remove that row and column from A, and then
*> either the same row (SIDE='L' ) or column (SIDE='R' ) of B is assumed
*> 0 and set before exit. It is not required to be set before entry.
*> Then we solve the remaining triangular system, and re-embed it
*> in the original storage format.
*> See further details for a visual representation of what this
*> subroutine solves.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] SIDE
*> \verbatim
*>          SIDE is CHARACTER*1
*>           On entry, SIDE specifies whether op( A ) appears on the left
*>           or right of X as follows:
*>
*>              SIDE = 'L' or 'l' op( A )*X = alpha*B.
*>
*>              SIDE = 'R' or 'r' X*op( A ) = alpha*B.
*> \endverbatim
*>
*> \param[in] UPLO
*> \verbatim
*>          UPLO is CHARACTER*1
*>           On entry, UPLO specifies whether the matrix A is an upper or
*>           lower triangular matrix as follows:
*>
*>              UPLO = 'U' or 'u' A is an upper triangular matrix.
*>
*>              UPLO = 'L' or 'l' A is a lower triangular matrix.
*> \endverbatim
*>
*> \param[in] TRANSA
*> \verbatim
*>          TRANSA is CHARACTER*1
*>           On entry, TRANSA specifies the form of op( A ) to be used in
*>           the matrix multiplication as follows:
*>
*>              TRANSA = 'N' or 'n' op( A ) = A.
*>
*>              TRANSA = 'T' or 't' op( A ) = A**T.
*>
*>              TRANSA = 'C' or 'c' op( A ) = A**T.
*> \endverbatim
*>
*> \param[in] DIAG
*> \verbatim
*>          DIAG is CHARACTER*1
*>           On entry, DIAG specifies whether or not A is unit triangular
*>           as follows:
*>
*>              DIAG = 'U' or 'u' A is assumed to be unit triangular.
*>
*>              DIAG = 'N' or 'n' A is not assumed to be unit
*>                                  triangular.
*> \endverbatim
*>
*> \param[in] M
*> \verbatim
*>          M is INTEGER
*>           On entry, M specifies the number of rows of B. M must be at
*>           least zero.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>           On entry, N specifies the number of columns of B. N must be
*>           at least zero.
*> \endverbatim
*>
*> \param[in] ALPHA
*> \verbatim
*>          ALPHA is COMPLEX.
*>           On entry, ALPHA specifies the scalar alpha. When alpha is
*>           zero then A is not referenced and B need not be set before
*>           entry.
*> \endverbatim
*>
*> \param[in] A
*> \verbatim
*>          A is COMPLEX array, dimension ( LDA, k ),
*>           where k is m when SIDE = 'L' or 'l'
*>             and k is n when SIDE = 'R' or 'r'.
*>           Before entry with UPLO = 'U' or 'u', the leading k by k
*>           upper triangular part of the array A must contain the upper
*>           triangular matrix and the strictly lower triangular part of
*>           A is not referenced.
*>           Before entry with UPLO = 'L' or 'l', the leading k by k
*>           lower triangular part of the array A must contain the lower
*>           triangular matrix and the strictly upper triangular part of
*>           A is not referenced.
*>           Note that when DIAG = 'U' or 'u', the diagonal elements of
*>           A are not referenced either, but are assumed to be unity.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>           On entry, LDA specifies the first dimension of A as declared
*>           in the calling (sub) program. When SIDE = 'L' or 'l' then
*>           LDA must be at least max( 1, m ), when SIDE = 'R' or 'r'
*>           then LDA must be at least max( 1, n ).
*> \endverbatim
*>
*> \param[in,out] B
*> \verbatim
*>          B is COMPLEX array, dimension ( LDB, N )
*>           Before entry, the leading m by n part of the array B must
*>           contain the right-hand side matrix B, and on exit is
*>           overwritten by the solution matrix X.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>           On entry, LDB specifies the first dimension of B as declared
*>           in the calling (sub) program. LDB must be at least
*>           max( 1, m ).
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
*> \ingroup trsm
*
*> \par Further Details:
*  =====================
*>
*> \verbatim
*> The following illustrative example for a 3 by 4 system with a
*> zero pivot in the second diagonal. We only show the non-tranposed case
*> but that does not affect the structure of B
*>
*>
*> SIDE = 'L'
*>
*> ( Entry )
*>       |----------------------|          |-----------------------------|
*>       | a_{11} a_{12} a_{13} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      a_{23} |    B =   | b_{21} b_{22} b_{23} b_{24} |
*>       | 0      0      a_{33} |          | b_{31} b_{32} b_{33} b_{34} |
*>       |----------------------|          |-----------------------------|
*>
*> ( Assumed Structure )
*>       |----------------------|          |-----------------------------|
*>       | a_{11} 0      a_{13} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      0      |    B =   | 0      0      0      0      |
*>       | 0      0      a_{33} |          | b_{31} b_{32} b_{33} b_{34} |
*>       |----------------------|          |-----------------------------|
*>
*>
*> SIDE = 'R'
*>
*> ( Entry )
*>       |-----------------------------|          |-----------------------------|
*>       | a_{11} a_{12} a_{13} a_{14} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      a_{23} a_{24} |    B =   | b_{21} b_{22} b_{23} b_{24} |
*>       | 0      0      a_{33} a_{34} |          | b_{31} b_{32} b_{33} b_{34} |
*>       | 0      0      0      a_{44} |          |-----------------------------|
*>       |-----------------------------|
*>
*> ( Assumed Structure )
*>       |-----------------------------|          |-----------------------------|
*>       | a_{11} 0      a_{13} a_{14} |          | b_{11} 0      b_{13} b_{14} |
*>  A =  | 0      0      0      0      |    B =   | b_{21} 0      b_{23} b_{24} |
*>       | 0      0      a_{33} a_{34} |          | b_{31} 0      b_{33} b_{34} |
*>       | 0      0      0      a_{44} |          |-----------------------------|
*>       |-----------------------------|
*> \endverbatim
*  =====================================================================
      SUBROUTINE CTRSM_LVL2_MOD(SIDE, UPLO, TRANSA, DIAG, M, N,
     $      ALPHA, A, LDA, B, LDB)
      IMPLICIT NONE
*     .. Scalar Arguments ..
      COMPLEX ALPHA
      INTEGER LDA,LDB,M,N
      CHARACTER DIAG,SIDE,TRANSA,UPLO
*     ..
*     .. Array Arguments ..
      COMPLEX A(LDA,*),B(LDB,*)
*     ..
*
*  =====================================================================
*
*     .. External Functions ..
      LOGICAL LSAME
      EXTERNAL LSAME
*     ..
*     .. External Subroutines ..
      EXTERNAL XERBLA, CLASET, CSCAL, CTRSM
*     ..
*     .. Intrinsic Functions ..
      INTRINSIC MAX,CONJG
*     ..
*     .. Local Scalars ..
      COMPLEX TEMP
      INTEGER I,INFO,J,K,NROWA
      LOGICAL LSIDE,NOUNIT,UPPER,NOTRAN,CONJA
*     ..
*     .. Parameters ..
      COMPLEX ONE,ZERO
      PARAMETER (ONE=(1.0E+0,0.0E+0),ZERO=(0.0E+0,0.0E+0))
*     ..
*
*     Test the input parameters.
*
      LSIDE = LSAME(SIDE,'L')
      IF (LSIDE) THEN
         NROWA = M
      ELSE
         NROWA = N
      END IF
      UPPER = LSAME(UPLO,'U')
*
      INFO = 0
      IF ((.NOT.LSIDE) .AND. (.NOT.LSAME(SIDE,'R'))) THEN
         INFO = 1
      ELSE IF ((.NOT.UPPER) .AND. (.NOT.LSAME(UPLO,'L'))) THEN
         INFO = 2
      ELSE IF ((.NOT.LSAME(TRANSA,'N')) .AND.
     +         (.NOT.LSAME(TRANSA,'T')) .AND.
     +         (.NOT.LSAME(TRANSA,'C'))) THEN
         INFO = 3
      ELSE IF ((.NOT.LSAME(DIAG,'U')) .AND.
     +         (.NOT.LSAME(DIAG,'N'))) THEN
         INFO = 4
      ELSE IF (M.LT.0) THEN
         INFO = 5
      ELSE IF (N.LT.0) THEN
         INFO = 6
      ELSE IF (LDA.LT.MAX(1,NROWA)) THEN
         INFO = 9
      ELSE IF (LDB.LT.MAX(1,M)) THEN
         INFO = 11
      END IF
      IF (INFO.NE.0) THEN
         CALL XERBLA('CTRSM_LVL2_MOD',INFO)
         RETURN
      END IF
*
*     Quick return if possible.
*
      IF (M.EQ.0 .OR. N.EQ.0) RETURN
*
*     And when alpha.eq.zero.
*
      IF (ALPHA.EQ.ZERO) THEN

         CALL CLASET('All', M, N, ZERO, ZERO, B, LDB)
         RETURN
      END IF
*
*
*     Start the operations.
*
      NOUNIT = LSAME(DIAG,'N')
      NOTRAN = LSAME(TRANSA,'N')
      CONJA = LSAME(TRANSA,'C')
*
*     If the matrix is unit triangular, it's exactly the same as a trsm
*     so rely on the existing routine
*
      IF( .NOT.NOUNIT ) THEN
         CALL CTRSM(SIDE, UPLO, TRANSA, DIAG, M, N, ALPHA, A, LDA,
     $      B, LDB)
         RETURN
      END IF
*
*     Pre-scale by alpha if necessary
*
      IF (ALPHA.NE.ONE) THEN
         DO J = 1,N
            CALL CSCAL(M, ALPHA, B(1,J), 1)
         END DO
      END IF

      IF (LSIDE) THEN
         IF (NOTRAN) THEN
            IF (UPPER) THEN
               DO J = 1,N
                  DO K = M,1,-1
                     IF (NOUNIT) THEN
                        IF (A(K,K).EQ.ZERO) THEN
                           B(K,J) = ZERO
                        ELSE
                           B(K,J) = B(K,J)/A(K,K)
                           TEMP = B(K,J)
                           DO I = 1,K-1
                              B(I,J) = B(I,J)-TEMP*A(I,K)
                           END DO
                        END IF
                     ELSE
                        TEMP = B(K,J)
                        DO I = 1,K-1
                           B(I,J) = B(I,J)-TEMP*A(I,K)
                        END DO
                     END IF
                  END DO
               END DO
            ELSE ! A is lower triangular
               DO J = 1,N
                  DO K = 1,M
                     IF (NOUNIT) THEN
                        IF (A(K,K).EQ.ZERO) THEN
                           B(K,J) = ZERO
                        ELSE
                           B(K,J) = B(K,J)/A(K,K)
                           TEMP = B(K,J)

                           DO I = K+1,M
                              B(I,J) = B(I,J)-TEMP*A(I,K)
                           END DO
                        END IF
                     ELSE
                        TEMP = B(K,J)
                        DO I = K+1,M
                           B(I,J) = B(I,J)-TEMP*A(I,K)
                        END DO
                     END IF
                  END DO
               END DO
            END IF
         ELSE IF( CONJA ) THEN ! A is conjugate transposed
            IF (UPPER) THEN
               DO J = 1, N
                  DO I = 1, M
                     IF( NOUNIT.AND.(A(I,I).EQ.ZERO) ) THEN
                        B(I,J) = ZERO
                     ELSE
                        TEMP = B(I,J)
                        DO K = 1, I-1
                           TEMP = TEMP - CONJG(A(K,I))*B(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / CONJG(A(I,I))
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END IF
                  END DO
               END DO
            ELSE ! A is lower triangular
               DO J=N,1,-1
                  DO I = M, 1, -1
                     IF( NOUNIT.AND.(A(I,I).EQ.ZERO) ) THEN
                        B(I,J) = ZERO
                     ELSE
                        TEMP = B(I,J)
                        DO K = M, I+1, -1
                           TEMP = TEMP - CONJG(A(K,I))*B(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / CONJG(A(I,I))
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END IF
                  END DO
               END DO
            END IF
         ELSE ! A is transposed
            IF (UPPER) THEN
               DO J = 1, N
                  DO I = 1, M
                     IF( NOUNIT.AND.(A(I,I).EQ.ZERO) ) THEN
                        B(I,J) = ZERO
                     ELSE
                        TEMP = B(I,J)
                        DO K = 1, I-1
                           TEMP = TEMP - A(K,I)*B(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(I,I)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END IF
                  END DO
               END DO
            ELSE ! A is lower triangular
               DO J=N,1,-1
                  DO I = M, 1, -1
                     IF( NOUNIT.AND.(A(I,I).EQ.ZERO) ) THEN
                        B(I,J) = ZERO
                     ELSE
                        TEMP = B(I,J)
                        DO K = M, I+1, -1
                           TEMP = TEMP - A(K,I)*B(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(I,I)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END IF
                  END DO
               END DO
            END IF
         END IF
      ELSE ! A is on the right
         IF (NOTRAN) THEN
            IF (UPPER) THEN
               DO J = 1, N
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = 1, M
                        TEMP = B(I,J)
                        DO K = 1, J-1
                           TEMP = TEMP - B(I,K)*A(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(J,J)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            ELSE
               DO J = N, 1, -1
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = M, 1, -1
                        TEMP = B(I,J)
                        DO K = N, J+1, -1
                           TEMP = TEMP - B(I,K) * A(K,J)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(J,J)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            END IF
         ELSE IF( CONJA ) THEN ! A is conjugate transposed
            IF (UPPER) THEN
               DO J = N, 1, -1
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = M, 1, -1
                        TEMP = B(I,J)
                        DO K = N, J+1, -1
                           TEMP = TEMP - B(I,K) * CONJG(A(J,K))
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / CONJG(A(J,J))
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            ELSE
               DO J = 1, N
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = 1, M
                        TEMP = B(I,J)
                        DO K = 1, J-1
                           TEMP = TEMP - B(I,K)*CONJG(A(J,K))
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / CONJG(A(J,J))
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            END IF
         ELSE ! A is transposed
            IF (UPPER) THEN
               DO J = N, 1, -1
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = M, 1, -1
                        TEMP = B(I,J)
                        DO K = N, J+1, -1
                           TEMP = TEMP - B(I,K) * A(J,K)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(J,J)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            ELSE
               DO J = 1, N
                  IF( NOUNIT.AND.(A(J,J).EQ.ZERO) ) THEN
                     CALL CLASET('All', M, 1, ZERO, ZERO,
     $                  B(1,J), LDB)
                  ELSE
                     DO I = 1, M
                        TEMP = B(I,J)
                        DO K = 1, J-1
                           TEMP = TEMP - B(I,K)*A(J,K)
                        END DO
                        IF( NOUNIT ) THEN
                           B(I,J) = TEMP / A(J,J)
                        ELSE
                           B(I,J) = TEMP
                        END IF
                     END DO
                  END IF
               END DO
            END IF
         END IF
      END IF
      RETURN
*
*     End of CTRSM
*
      END
