*> \brief \b ICLAPB
*
*  =========== DOCUMENTATION ===========
*
*> \par Purpose:
*  =============
*>
*> \details \b Purpose:
*> \verbatim
*>
*> ICLAPB computes the start index of the previous block for CTGEVC3.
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
      INTEGER FUNCTION ICLAPB(CURR, BSIZE)
      IMPLICIT NONE
      INTEGER CURR, BSIZE
      ICLAPB = MAX(1, CURR - BSIZE + 1)
      RETURN
      END FUNCTION ICLAPB
