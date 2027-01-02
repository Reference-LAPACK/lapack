*> \brief \b ISLANB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ISLANB computes the end index of the next block for STGEVC3.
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
      INTEGER FUNCTION ISLANB(S, N, LDS, CURR, BSIZE)
      IMPLICIT NONE
      INTEGER N, LDS, CURR, BSIZE
      REAL S(LDS, *)
      INTEGER IDX
*
      IDX = MIN(N, CURR + BSIZE - 1)
*
*     Check if the boundary splits a 2x2 block.
*     If the subdiagonal element at the boundary is non-zero, increment
*     the index to include the rest of the 2x2 block.
      IF (IDX .LT. N) THEN
         IF (S(IDX + 1, IDX) .NE. 0.0E0) THEN
            IDX = IDX + 1
         END IF
      END IF
*
      ISLANB = IDX
      RETURN
      END
