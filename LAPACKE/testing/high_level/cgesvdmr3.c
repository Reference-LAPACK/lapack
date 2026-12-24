#include <math.h>

#include "lapacke_test.h"

#define M LAPACKE_TEST_M
#define N LAPACKE_TEST_N
#define LD LAPACKE_TEST_LD

/* A cgesvdmr3 call with singular vectors for the M-by-N A in the given
 * layout. */
#define LAPACKE_CGESVDMR3_CALL(layout)                                         \
    API_SUFFIX(LAPACKE_cgesvdmr3)(layout, 'V', 'V', 'A', M, N, a, LD, 0.0f,    \
                                  0.0f, 0, 0, &ns, s, u, LD, vt, LD, superb)

/* One call with singular vectors: refill the rows-by-cols A, schedule the
 * malloc failure countdown and check the info result of a cgesvdmr3 call in
 * the indexed layout. */
#define LAPACKE_CGESVDMR3_TEST(layout_index, rows, cols, countdown, name,      \
                               expected)                                       \
    do {                                                                       \
        const int layout = lapacke_test_layouts[layout_index];                 \
        lapacke_test_cfill(layout, rows, cols, a, LD);                         \
        lapacke_test_schedule_malloc_failure(countdown);                       \
        lapacke_test_check(name, lapacke_test_layout_names[layout_index],      \
                           API_SUFFIX(LAPACKE_cgesvdmr3)(                      \
                               layout, 'V', 'V', 'A', rows, cols, a, LD, 0.0f, \
                               0.0f, 0, 0, &ns, s, u, LD, vt, LD, superb),     \
                           expected);                                          \
    } while (0)

LAPACKE_TEST(cgesvdmr3)
{
    lapack_complex_float a[LD * LD], u[LD * LD], vt[LD * LD];
    float s[LD];
    lapack_int ns, superb[12 * LD];

    /* With singular vectors, CGESVDMR3 needs an IWORK of 24*MIN(M,N)
     * entries and an RWORK of 7*MIN(M,N)**2 + 41*MIN(M,N) entries, which
     * LAPACKE allocates; the test allocator fails the test when a call
     * writes past the end of a LAPACKE allocation. M > N and M < N take
     * the QR and the LQ path. */
    for (size_t l = 0; l < 2; l++) {
        LAPACKE_CGESVDMR3_TEST(l, M, N, -1, "cgesvdmr3 M > N", 0);
        lapacke_test_check("cgesvdmr3 M > N singular values found",
                           lapacke_test_layout_names[l], ns, N);
        LAPACKE_CGESVDMR3_TEST(l, N, M, -1, "cgesvdmr3 M < N", 0);
        lapacke_test_check("cgesvdmr3 M < N singular values found",
                           lapacke_test_layout_names[l], ns, N);

        /* A NaN in A is an error in argument 7: LAPACKE's NaN check rejects
         * it, and with the check disabled CGESVDMR3 itself does, as it
         * does an infinity. */
        const int layout = lapacke_test_layouts[l];
        LAPACKE_TEST_CNAN_SWEEP("cgesvdmr3 a", l, M, N, a, LD,
                                lapacke_test_region_full, -7,
                                lapacke_test_cfill(layout, M, N, a, LD),
                                LAPACKE_CGESVDMR3_CALL(layout));

        LAPACKE_set_nancheck(0);
        lapacke_test_cfill(layout, M, N, a, LD);
        a[1 + LD] = lapacke_test_cnan();
        lapacke_test_check("cgesvdmr3 NaN with nancheck off",
                           lapacke_test_layout_names[l],
                           LAPACKE_CGESVDMR3_CALL(layout), -7);
        LAPACKE_set_nancheck(1);

        lapacke_test_cfill(layout, M, N, a, LD);
        a[1 + LD] = lapack_make_complex_float(HUGE_VALF, 0.0f);
        lapacke_test_check("cgesvdmr3 infinity", lapacke_test_layout_names[l],
                           LAPACKE_CGESVDMR3_CALL(layout), -7);
    }

    /* Column-major: the workspace, RWORK and IWORK are the only
     * allocations. */
    LAPACKE_CGESVDMR3_TEST(0, M, N, 0, "cgesvdmr3 work alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(0, M, N, 1, "cgesvdmr3 rwork alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(0, M, N, 2, "cgesvdmr3 iwork alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);

    /* Scheduled one past the last column-major allocation: the failure must
     * not fire, so the call must succeed and the count must match exactly. */
    LAPACKE_CGESVDMR3_TEST(0, M, N, 3, "cgesvdmr3 allocation count", 0);
    lapacke_test_check_alloc_count("cgesvdmr3 col-major allocation count");

    /* Row-major: allocation order is the workspace, RWORK and IWORK, then
     * the transposed copies of A, U and VT inside the middle level. */
    LAPACKE_CGESVDMR3_TEST(1, M, N, 0, "cgesvdmr3 work alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(1, M, N, 1, "cgesvdmr3 rwork alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(1, M, N, 2, "cgesvdmr3 iwork alloc failure",
                           LAPACK_WORK_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(1, M, N, 3, "cgesvdmr3 transpose alloc failure (a)",
                           LAPACK_TRANSPOSE_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(1, M, N, 4, "cgesvdmr3 transpose alloc failure (u)",
                           LAPACK_TRANSPOSE_MEMORY_ERROR);
    LAPACKE_CGESVDMR3_TEST(1, M, N, 5, "cgesvdmr3 transpose alloc failure (vt)",
                           LAPACK_TRANSPOSE_MEMORY_ERROR);

    /* Scheduled one past the last row-major allocation: fires if the call
     * allocates more than expected. */
    LAPACKE_CGESVDMR3_TEST(1, M, N, 6, "cgesvdmr3 allocation count", 0);
    lapacke_test_check_alloc_count("cgesvdmr3 row-major allocation count");

    /* An invalid matrix_layout must be rejected as an error in argument 1,
     * before any allocation: the scheduled failure must not fire. */
    LAPACKE_CGESVDMR3_TEST(2, M, N, 0, "cgesvdmr3 invalid matrix_layout", -1);
    lapacke_test_check_alloc_count("cgesvdmr3 invalid layout allocation count");
}
