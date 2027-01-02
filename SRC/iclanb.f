*> \brief \b ICLANB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ICLANB computes the end index of the next block for CTGEVC3.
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
      INTEGER FUNCTION ICLANB(N, CURR, BSIZE)
      IMPLICIT NONE
      INTEGER N, CURR, BSIZE
      ICLANB = MIN(N, CURR + BSIZE - 1)
      RETURN
      END FUNCTION ICLANB
