*> \brief \b DLATRN
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> DLATRN performs an in-place transpose of an N-by-N DOUBLE PRECISION
*> matrix A using a cache-blocked iteration scheme.
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrix A.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is DOUBLE PRECISION array, dimension (LDA, N)
*>          On entry, the N-by-N matrix to be transposed.
*>          On exit, A is overwritten by its transpose.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>          The leading dimension of the array A.  LDA >= max(1,N).
*> \endverbatim
      SUBROUTINE DLATRN( N, A, LDA )
      IMPLICIT NONE
*
*     Cache-optimized in-place transpose for an N-by-N real matrix A.
*
      INTEGER            N, LDA
      DOUBLE PRECISION   A( LDA, * )
*
      INTEGER            BSIZE
      PARAMETER          ( BSIZE = 8 )
*
      DOUBLE PRECISION   BUFF1( BSIZE, BSIZE ), TEMP
      INTEGER            I, J, II, JJ, K, KK, R, M1, M2, OFF
*
      IF ( N .LE. 1 ) THEN
         RETURN
      END IF
*
      IF ( N .LE. BSIZE ) THEN
         DO I = 1, N
            DO J = I + 1, N
               TEMP = A( J, I )
               A( J, I ) = A( I, J )
               A( I, J ) = TEMP
            END DO
         END DO
         RETURN
      END IF
*
      R = MOD( N, BSIZE )
      OFF = 0
*
      IF ( R .NE. 0 ) THEN
         M1 = ( R + BSIZE ) / 2
         M2 = BSIZE - M1 + R
*
*        Transpose first diagonal block (1:M1, 1:M1)
*
         DO I = 1, M1
            DO J = I + 1, M1
               TEMP = A( J, I )
               A( J, I ) = A( I, J )
               A( I, J ) = TEMP
            END DO
         END DO
*
*        Swap off-diagonal corner blocks (M1+1:M1+M2, 1:M1) and (1:M1, M1+1:M1+M2)
*
         DO I = 1, M1
            DO J = 1, M2
               BUFF1( I, J ) = A( M1 + J, I )
            END DO
         END DO
         DO I = 1, M1
            DO J = 1, M2
               A( M1 + J, I ) = A( I, M1 + J )
            END DO
         END DO
         DO J = 1, M2
            DO I = 1, M1
               A( I, M1 + J ) = BUFF1( I, J )
            END DO
         END DO
*
*        Transpose second diagonal block (M1+1:M1+M2, M1+1:M1+M2)
*
         DO I = M1 + 1, M1 + M2
            DO J = I + 1, M1 + M2
               TEMP = A( J, I )
               A( J, I ) = A( I, J )
               A( I, J ) = TEMP
            END DO
         END DO
*
*        Swap remaining strips with blocks of size BSIZE
*
         DO J = M1 + M2 + 1, N, BSIZE
*           Top blocks: (J:J+BSIZE-1, 1:M1) <-> (1:M1, J:J+BSIZE-1)
            DO I = 1, M1
               DO KK = 1, BSIZE
                  BUFF1( I, KK ) = A( J + KK - 1, I )
               END DO
            END DO
            DO I = 1, M1
               DO KK = 1, BSIZE
                  A( J + KK - 1, I ) = A( I, J + KK - 1 )
               END DO
            END DO
            DO KK = 1, BSIZE
               DO I = 1, M1
                  A( I, J + KK - 1 ) = BUFF1( I, KK )
               END DO
            END DO
*
*           Lower blocks: (J:J+BSIZE-1, M1+1:M1+M2) <-> (M1+1:M1+M2, J:J+BSIZE-1)
            DO II = 1, M2
               DO KK = 1, BSIZE
                  BUFF1( II, KK ) = A( J + KK - 1, M1 + II )
               END DO
            END DO
            DO II = 1, M2
               DO KK = 1, BSIZE
                  A( J + KK - 1, M1 + II ) = A( M1 + II, J + KK - 1 )
               END DO
            END DO
            DO KK = 1, BSIZE
               DO II = 1, M2
                  A( M1 + II, J + KK - 1 ) = BUFF1( II, KK )
               END DO
            END DO
         END DO
*
         OFF = M1 + M2
      END IF
*
*     Remaining trailing submatrix has dimension divisible by BSIZE
*
      DO I = OFF + 1, N, BSIZE
*        Transpose diagonal block
         DO II = I, I + BSIZE - 1
            DO JJ = II + 1, I + BSIZE - 1
               TEMP = A( JJ, II )
               A( JJ, II ) = A( II, JJ )
               A( II, JJ ) = TEMP
            END DO
         END DO
*        Out-of-place transposes on non-overlapping off-diagonal blocks
         DO J = I + BSIZE, N, BSIZE
            DO K = 1, BSIZE
               II = I + K - 1
               DO KK = 1, BSIZE
                  JJ = J + KK - 1
                  BUFF1( K, KK ) = A( JJ, II )
               END DO
            END DO
            DO K = 1, BSIZE
               II = I + K - 1
               DO KK = 1, BSIZE
                  JJ = J + KK - 1
                  A( JJ, II ) = A( II, JJ )
               END DO
            END DO
            DO KK = 1, BSIZE
               JJ = J + KK - 1
               DO K = 1, BSIZE
                  II = I + K - 1
                  A( II, JJ ) = BUFF1( K, KK )
               END DO
            END DO
         END DO
      END DO
*
      RETURN
      END
