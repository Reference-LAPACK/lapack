*> \brief \b ZLAREV
*
* =========== DOCUMENTATION ===========
*
*> \par Purpose:
* =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ZLAREV reverses the order of the rows and/or columns of a given
*> N-by-N COMPLEX*16 matrix A.
*> \endverbatim
*
* Arguments:
* ==========
*
*> \param[in] WHICH
*> \verbatim
*>          WHICH is CHARACTER*1
*>          Specifies whether to reverse rows, columns, or both:
*>          = 'B': Reverse both rows and columns.
*>          = 'R': Reverse rows only.
*>          = 'C': Reverse columns only.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the square matrix A.  N >= 0.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is COMPLEX*16 array, dimension (LDA, N)
*>          On entry, the matrix A to be reversed.
*>          On exit, the elements of A have been swapped according to WHICH.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>          The leading dimension of the array A.
*> \endverbatim
      SUBROUTINE ZLAREV( WHICH, N, A, LDA )
      IMPLICIT NONE
*
*     Reverse (R)ows, (C)olumns, or (B)oth of an N-by-N double complex
*     matrix A.
*
      CHARACTER          WHICH
      INTEGER            N, LDA
      COMPLEX*16         A( LDA, * )
*
      LOGICAL            ODD
      INTEGER            I, J, N2, NI, NJ
      COMPLEX*16         VA, VB, VC, VD, TEMP
*
      LOGICAL            LSAME
      EXTERNAL           LSAME
*
      IF ( N .LE. 1 ) THEN
         RETURN
      END IF
*
      N2 = N / 2
      IF ( LSAME( WHICH, 'B' ) ) THEN
         ODD = ( MOD( N, 2 ) .NE. 0 )
         DO J = 1, N2
            NJ = N + 1 - J
            DO I = 1, N2
               NI = N + 1 - I
               VA = A( I, J )
               VB = A( I, NJ )
               VC = A( NI, J )
               VD = A( NI, NJ )
               A( I, J ) = VD
               A( I, NJ ) = VC
               A( NI, J ) = VB
               A( NI, NJ ) = VA
            END DO
            IF ( ODD ) THEN
               TEMP = A( N2 + 1, J )
               A( N2 + 1, J ) = A( N2 + 1, NJ )
               A( N2 + 1, NJ ) = TEMP
            END IF
         END DO
         IF ( ODD ) THEN
            J = N2 + 1
            DO I = 1, N2
               NI = N + 1 - I
               TEMP = A( I, J )
               A( I, J ) = A( NI, J )
               A( NI, J ) = TEMP
            END DO
         END IF
      ELSE IF ( LSAME( WHICH, 'R' ) ) THEN
         DO J = 1, N
            DO I = 1, N2
               NI = N + 1 - I
               TEMP = A( I, J )
               A( I, J ) = A( NI, J )
               A( NI, J ) = TEMP
            END DO
         END DO
      ELSE IF ( LSAME( WHICH, 'C' ) ) THEN
         DO J = 1, N2
            NJ = N + 1 - J
            DO I = 1, N
               TEMP = A( I, J )
               A( I, J ) = A( I, NJ )
               A( I, NJ ) = TEMP
            END DO
         END DO
      END IF
*
      RETURN
      END
