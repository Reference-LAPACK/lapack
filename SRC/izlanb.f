*> \brief \b IZLANB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> IZLANB computes the end index of the next block for ZTGEVC3.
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
      INTEGER FUNCTION IZLANB(N, CURR, BSIZE)
      IMPLICIT NONE
      INTEGER N, CURR, BSIZE
      IZLANB = MIN(N, CURR + BSIZE - 1)
      RETURN
      END FUNCTION IZLANB
