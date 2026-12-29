*> \brief \b DTRTRI_MOD
*
*  =========== DOCUMENTATION ===========
*
* Online html documentation available at
*            http://www.netlib.org/lapack/explore-html/
*
*> Download DTRTRI_MOD + dependencies
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.tgz?format=tgz&filename=/lapack/lapack_routine/dtrtri_mod.f">
*> [TGZ]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.zip?format=zip&filename=/lapack/lapack_routine/dtrtri_mod.f">
*> [ZIP]</a>
*> <a href="http://www.netlib.org/cgi-bin/netlibfiles.txt?format=txt&filename=/lapack/lapack_routine/dtrtri_mod.f">
*> [TXT]</a>
*
*  Definition:
*  ===========
*
*     RECURSIVE SUBROUTINE DTRTRI_MOD( UPLO, DIAG, N, A, LDA, INFO )
*
*       .. Scalar Arguments ..
*       CHARACTER DIAG, UPLO
*       INTEGER INFO, LDA, N
*       ..
*       .. Array Arguments ..
*       DOUBLE PRECISION A( LDA, * )
*       ..
*
*
*> \par Purpose:
*  =============
*>
*> \verbatim
*>
*> DTRTRI_MOD computes the modified inverse of a real upper
*> or lower triangular matrix A, allowing zero diagonal entries.
*>
*> Let I denote the index set of nonzero diagonal entries of A
*> (all indices if DIAG = 'U'). We define the modified inverse G as
*>
*>     G(I,I) = inv(A(I,I)),
*>
*> with all other entries of G equal to zero. If I is empty, G = 0.
*> The principal submatrix A(I,I) is triangular and nonsingular.
*> Off-diagonal entries in excluded rows and columns need not be
*> zero on entry. If A is nonsingular, G is its ordinary inverse.
*> In general, G is not the Moore-Penrose pseudoinverse of A.
*>
*> This is the recursive Level 3 BLAS version of the algorithm.
*> DTRTI2_MOD is used for the unblocked base case.
*> \endverbatim
*
*  Arguments:
*  ==========
*
*> \param[in] UPLO
*> \verbatim
*>          UPLO is CHARACTER*1
*>          = 'U': A is upper triangular;
*>          = 'L': A is lower triangular.
*> \endverbatim
*>
*> \param[in] DIAG
*> \verbatim
*>          DIAG is CHARACTER*1
*>          = 'N': A is non-unit triangular;
*>          = 'U': A is unit triangular.
*> \endverbatim
*>
*> \param[in] N
*> \verbatim
*>          N is INTEGER
*>          The order of the matrix A. N >= 0.
*> \endverbatim
*>
*> \param[in,out] A
*> \verbatim
*>          A is DOUBLE PRECISION array, dimension (LDA,N)
*>          On entry, the triangular matrix A. If UPLO = 'U', the
*>          leading N-by-N upper triangular part of the array A contains
*>          the upper triangular matrix, and the strictly lower
*>          triangular part of A is not referenced. If UPLO = 'L', the
*>          leading N-by-N lower triangular part of the array A contains
*>          the lower triangular matrix, and the strictly upper
*>          triangular part of A is not referenced. If DIAG = 'U', the
*>          diagonal elements of A are also not referenced and are
*>          assumed to be 1.
*>          On exit, the modified triangular inverse G of the original
*>          matrix, in the same storage format. For DIAG = 'N', rows
*>          and columns corresponding to zero input diagonal entries
*>          are zero in the stored triangle. For DIAG = 'U', the
*>          diagonal is unchanged and implicitly equal to 1.
*> \endverbatim
*>
*> \param[in] LDA
*> \verbatim
*>          LDA is INTEGER
*>          The leading dimension of the array A. LDA >= max(1,N).
*> \endverbatim
*>
*> \param[out] INFO
*> \verbatim
*>          INFO is INTEGER
*>          = 0: successful exit, including zero diagonal entries
*>          < 0: if INFO = -i, the i-th argument had an illegal value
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
*> \ingroup trtri
*
*  =====================================================================
      RECURSIVE SUBROUTINE DTRTRI_MOD( UPLO, DIAG, N, A, LDA, INFO )
      IMPLICIT NONE
*
*  -- LAPACK computational routine --
*  -- LAPACK is a software package provided by Univ. of Tennessee,    --
*  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
*
*     .. Scalar Arguments ..
      CHARACTER          DIAG, UPLO
      INTEGER            INFO, LDA, N
*     ..
*     .. Array Arguments ..
      DOUBLE PRECISION   A( LDA, * )
*     ..
*
*  =====================================================================
*
*     .. Parameters ..
      DOUBLE PRECISION   ONE, ZERO
      PARAMETER          ( ONE = 1.0D+0, ZERO = 0.0D+0 )
*     ..
*     .. Local Scalars ..
      LOGICAL            NOUNIT, UPPER
      INTEGER            K, J, JB, NB, NX
*     ..
*     .. External Functions ..
      LOGICAL            LSAME
      INTEGER            ILAENV
      EXTERNAL           LSAME, ILAENV
*     ..
*     .. External Subroutines ..
      EXTERNAL XERBLA, DTRTI2_MOD, DTRMM, DTRSM_MOD
*     ..
*     .. Intrinsic Functions ..
      INTRINSIC          MAX, MIN
*     ..
*     .. Executable Statements ..
*
*     Test the input parameters.
*
      INFO = 0
      UPPER = LSAME( UPLO, 'U' )
      NOUNIT = LSAME( DIAG, 'N' )
      IF( .NOT.UPPER .AND. .NOT.LSAME( UPLO, 'L' ) ) THEN
         INFO = -1
      ELSE IF( .NOT.NOUNIT .AND. .NOT.LSAME( DIAG, 'U' ) ) THEN
         INFO = -2
      ELSE IF( N.LT.0 ) THEN
         INFO = -3
      ELSE IF( LDA.LT.MAX( 1, N ) ) THEN
         INFO = -5
      END IF
      IF( INFO.NE.0 ) THEN
         CALL XERBLA( 'DTRTRI_MOD', -INFO )
         RETURN
      END IF
*
*     Quick return if possible
*
      IF( N.EQ.0 )
     $   RETURN
*
*     Determine when to crossover to level2 version.
*
      NX = ILAENV( 3, 'DTRTRI_MOD', UPLO // DIAG, N, -1, -1, -1 )
      IF( N.LE.NX.OR.N.EQ.1 ) THEN
         CALL DTRTI2_MOD(UPLO, DIAG, N, A, LDA, INFO)
         RETURN
      END IF

      K = N/2

      IF( UPPER ) THEN
*
*        Compute X_{22}
*
         CALL DTRTRI_MOD('Upper', DIAG, N-K, A(K+1,K+1), LDA, INFO)
*
*        Propagate to A_{12}
*
         CALL DTRMM('Right', 'Upper', 'No Transpose', DIAG, K, N-K,
     $      -ONE, A(K+1,K+1), LDA, A(1,K+1), LDA)
*
*        Solve for X_{12}
*
         CALL DTRSM_MOD('Left', 'Upper', 'No Transpose', DIAG,
     $      K, N-K, ONE, A, LDA, A(1,K+1), LDA)
*
*        Solve for X_{11}
*
         CALL DTRTRI_MOD('Upper', DIAG, K, A, LDA, INFO)
      ELSE ! A is lower
*
*        Compute X_{11}
*
         CALL DTRTRI_MOD('Lower', DIAG, K, A, LDA, INFO)
*
*        Propagate to A_{21}
*
         CALL DTRMM('Right', 'Lower', 'No Transpose', DIAG, N-K, K,
     $      -ONE, A, LDA, A(K+1,1), LDA)
*
*        Solve for X_{21}
*
         CALL DTRSM_MOD('Left', 'Lower', 'No Transpose', DIAG,
     $      N-K, K, ONE, A(K+1,K+1), LDA, A(K+1,1), LDA)
*
*        Compute X_{22}
*
         CALL DTRTRI_MOD('Lower', DIAG, N-K, A(K+1,K+1), LDA, INFO)
      END IF

      END SUBROUTINE
