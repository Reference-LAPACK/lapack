*> \brief \b IDLAPB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> IDLAPB computes the start index of the previous block for DTGEVC3.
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
      INTEGER FUNCTION IDLAPB(S, LDS, CURR, BSIZE)
      IMPLICIT NONE
      INTEGER LDS, CURR, BSIZE
      DOUBLE PRECISION S(LDS, *)
      INTEGER IDX
*
      IDX = MAX(1, CURR - BSIZE + 1)
*
*     Check if the proposed boundary splits a 2x2 block.
*     If the subdiagonal element is non-zero, decrement IDX
*     to include the rest of the 2x2 block.
      IF (IDX .GT. 1) THEN
         IF (S(IDX, IDX - 1) .NE. 0.0D0) THEN
            IDX = IDX - 1
         END IF
      END IF
*
      IDLAPB = IDX
      RETURN
      END
