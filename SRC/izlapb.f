*> \brief \b IZLAPB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> IZLAPB computes the start index of the previous block for ZTGEVC3.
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
      INTEGER FUNCTION IZLAPB(CURR, BSIZE)
      IMPLICIT NONE
      INTEGER CURR, BSIZE
      IZLAPB = MAX(1, CURR - BSIZE + 1)
      RETURN
      END FUNCTION IZLAPB
