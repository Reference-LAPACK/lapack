*> \brief \b ZTRSM_LVL2_MOD solves a singular triangular system
*
*  =========== DOCUMENTATION ===========
*
* online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*  definition:
*  ===========
*
*       SUBROUTINE ZTRSM_LVL2_MOD(SIDE,UPLO,TRANSA,DIAG,M,N,ALPHA,A,LDA,B,LDB)
*
*       .. scalar arguments ..
*       COMPLEX*16 ALPHA
*       INTEGER LDA,LDB,M,N
*       CHARACTER DIAG,SIDE,TRANSA,UPLO
*       ..
*       .. array arguments ..
*       COMPLEX*16 A(LDA,*),B(LDB,*)
*       ..
*
*
*> \par purpose:
*  =============
*>
*> \verbatim
*>
*> ZTRSM_LVL2_MOD SOLVES ONE OF THE MATRIX EQUATIONS
*>
*>    op( A )*X = alpha*B, or X*op( A ) = alpha*B,
*>
*> where alpha is a scalar, X and B are m by n matrices, A is a unit, or
*> non-unit, upper or lower triangular matrix and op( A ) is one of
*>
*>    op( A ) = A or op( A ) = A**T.
*>
*> the matrix X is overwritten on B, and A may be singular as described
*> below:
*> this routine is a modification to trsm that allows us to solve
*> particular singular triangular systems. if a pivot in A is zero,
*> then we effectively remove that row and column from A, and then
*> either the same row (SIDE='L' ) or column (SIDE='R' ) of B is assumed
*> 0 and set before exit. it is not required to be set before entry.
*> then we solve the remaining triangular system, and re-embed it
*> in the original storage format.
*> see further details for a visual representation of what this
*> subroutine solves.
*> \endverbatim
*
*  arguments:
*  ==========
*
*> \param[in] SIDE
*> \verbatim
*>          SIDE is CHARACTER*1
*>           on entry, SIDE specifies whether op( A ) appears on the left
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
*>           on entry, UPLO specifies whether the matrix A is an upper or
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
*>           on entry, TRANSA specifies the form of op( A ) to be used in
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
*>           on entry, DIAG specifies whether or not A is unit triangular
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
*>           on entry, M specifies the number of rows of B. M must be at
*>           least zero.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>           on entry, N specifies the number of columns of B. N must be
*>           at least zero.
*> \endverbatim
*>
*> \param[in] ALPHA
*> \verbatim
*>          ALPHA is COMPLEX*16.
*>           on entry, ALPHA specifies the scalar alpha. when alpha is
*>           zero then A is not referenced and B need not be set before
*>           entry.
*> \endverbatim
*>
*> \param[in] A
*> \verbatim
*>          A is COMPLEX*16 array, dimension ( LDA, k ),
*>           where k is m when SIDE = 'L' or 'l'
*>             and k is n when SIDE = 'R' or 'r'.
*>           before entry with UPLO = 'U' or 'u', the leading k by k
*>           upper triangular part of the array A must contain the upper
*>           triangular matrix and the strictly lower triangular part of
*>           A is not referenced.
*>           before entry with UPLO = 'L' or 'l', the leading k by k
*>           lower triangular part of the array A must contain the lower
*>           triangular matrix and the strictly upper triangular part of
*>           A is not referenced.
*>           note that when DIAG = 'U' or 'u', the diagonal elements of
*>           A are not referenced either, but are assumed to be unity.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>           on entry, LDA specifies the first dimension of A as declared
*>           in the calling (sub) program. when SIDE = 'L' or 'l' then
*>           LDA must be at least max( 1, m ), when SIDE = 'R' or 'r'
*>           then LDA must be at least max( 1, n ).
*> \endverbatim
*>
*> \param[in,out] B
*> \verbatim
*>          B is COMPLEX*16 array, dimension ( LDB, N )
*>           before entry, the leading m by n part of the array B must
*>           contain the right-hand side matrix B, and on exit is
*>           overwritten by the solution matrix X.
*> \endverbatim
*>
*> \param[in] LDB
*> \verbatim
*>          LDB is INTEGER
*>           on entry, LDB specifies the first dimension of B as declared
*>           in the calling (sub) program. LDB must be at least
*>           max( 1, m ).
*> \endverbatim
*
*  authors:
*  ========
*
*> \author univ. of tennessee
*> \author univ. of california berkeley
*> \author univ. of colorado denver
*> \author NAG ltd.
*
*> \ingroup trsm
*
*> \par further details:
*  =====================
*>
*> \verbatim
*> the following illustrative example for a 3 by 4 system with a
*> zero pivot in the second diagonal. we only show the non-tranposed case
*> but that does not affect the structure of B
*>
*>
*> SIDE = 'L'
*>
*> ( entry )
*>       |----------------------|          |-----------------------------|
*>       | a_{11} a_{12} a_{13} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      a_{23} |    B =   | b_{21} b_{22} b_{23} b_{24} |
*>       | 0      0      a_{33} |          | b_{31} b_{32} b_{33} b_{34} |
*>       |----------------------|          |-----------------------------|
*>
*> ( assumed structure )
*>       |----------------------|          |-----------------------------|
*>       | a_{11} 0      a_{13} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      0      |    B =   | 0      0      0      0      |
*>       | 0      0      a_{33} |          | b_{31} b_{32} b_{33} b_{34} |
*>       |----------------------|          |-----------------------------|
*>
*>
*> SIDE = 'R'
*>
*> ( entry )
*>       |-----------------------------|          |-----------------------------|
*>       | a_{11} a_{12} a_{13} a_{14} |          | b_{11} b_{12} b_{13} b_{14} |
*>  A =  | 0      0      a_{23} a_{24} |    B =   | b_{21} b_{22} b_{23} b_{24} |
*>       | 0      0      a_{33} a_{34} |          | b_{31} b_{32} b_{33} b_{34} |
*>       | 0      0      0      a_{44} |          |-----------------------------|
*>       |-----------------------------|
*>
*> ( assumed structure )
*>       |-----------------------------|          |-----------------------------|
*>       | a_{11} 0      a_{13} a_{14} |          | b_{11} 0      b_{13} b_{14} |
*>  A =  | 0      0      0      0      |    B =   | b_{21} 0      b_{23} b_{24} |
*>       | 0      0      a_{33} a_{34} |          | b_{31} 0      b_{33} b_{34} |
*>       | 0      0      0      a_{44} |          |-----------------------------|
*>       |-----------------------------|
*> \endverbatim
*  =====================================================================
      SUBROUTINE ZTRSM_LVL2_MOD(SIDE, UPLO, TRANSA, DIAG, M, N,
     $      ALPHA, A, LDA, B, LDB)
      IMPLICIT NONE
*     .. scalar arguments ..
      COMPLEX*16 ALPHA
      INTEGER LDA,LDB,M,N
      CHARACTER DIAG,SIDE,TRANSA,UPLO
*     ..
*     .. array arguments ..
      COMPLEX*16 A(LDA,*),B(LDB,*)
*     ..
*
*  =====================================================================
*
*     .. external functions ..
      LOGICAL LSAME
      EXTERNAL LSAME
*     ..
*     .. external subroutines ..
      EXTERNAL XERBLA, ZLASET, ZSCAL, ZTRSM
*     ..
*     .. intrinsic functions ..
      INTRINSIC MAX,CONJG
*     ..
*     .. local scalars ..
      COMPLEX*16 TEMP
      INTEGER I,INFO,J,K,NROWA
      LOGICAL LSIDE,NOUNIT,UPPER,NOTRAN,CONJA
*     ..
*     .. parameters ..
      COMPLEX*16 ONE,ZERO
      PARAMETER (ONE=(1.0D+0,0.0D+0),ZERO=(0.0D+0,0.0D+0))
*     ..
*
*     test the input parameters.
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
         CALL XERBLA('ZTRSM_LVL2_MOD',INFO)
         RETURN
      END IF
*
*     quick return if possible.
*
      IF (M.EQ.0 .OR. N.EQ.0) RETURN
*
*     and when alpha.eq.zero.
*
      IF (ALPHA.EQ.ZERO) THEN

         CALL ZLASET('All', M, N, ZERO, ZERO, B, LDB)
         RETURN
      END IF
*
*     start the operations.
*
      NOUNIT = LSAME(DIAG,'N')
      NOTRAN = LSAME(TRANSA,'N')
      CONJA = LSAME(TRANSA,'C')
*
*     If the matrix is unit triangular, it's exactly the same as a trsm
*     so rely on the existing routine
*
      IF( .NOT.NOUNIT ) THEN
         CALL ZTRSM(SIDE, UPLO, TRANSA, DIAG, M, N, ALPHA, A, LDA,
     $      B, LDB)
         RETURN
      END IF
*
*     pre-scale by alpha if necessary
*
      IF (ALPHA.NE.ONE) THEN
         DO J = 1,N
            CALL ZSCAL(M, ALPHA, B(1,J), 1)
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
                     CALL ZLASET('All', M, 1, ZERO, ZERO,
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
*     end of ZTRSM
*
      END
