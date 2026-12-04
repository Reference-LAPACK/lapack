#include <float.h>
#include <math.h>
#include <stdio.h>

#include "lapacke_test.h"

LAPACKE_TEST(dgesvdq)
{
    enum { m = 3, n = 2, ld = 4 };
    const double tol = 64 * DBL_EPSILON;

    /* A = diag(1, 2) with a third zero row.
     * Full vectors exercise all three transposed buffers; LD adds padding. */
    for (size_t l = 0; l < 2; l++) {
        const int layout = lapacke_test_layouts[l];
        for (int high = 0; high <= 1; high++) {
            double a[ld * m], u[ld * m], v[ld * m];
            double s[n], rwork[2];
            double work[12];
            lapack_int iwork[n], rank = -1, info;
            char variant[32];

            snprintf(variant, sizeof(variant), "%s %s",
                     lapacke_test_layout_names[l], high ? "high" : "work");
            for (int i = 0; i < ld * m; i++)
                a[i] = u[i] = v[i] = 17;
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++)
                    a[l == 0 ? i + j * ld : i * ld + j] = 0;
            a[0] = 1;
            a[ld + 1] = 2;

            /* The documented workspace minima for this fixed full SVD are
             * LIWORK = 2, LWORK = 12, LRWORK = 2. */
            if (high)
                info = API_SUFFIX(LAPACKE_dgesvdq)(
                    layout, 'A', 'N', 'N', 'A', 'A', m, n, a, ld,
                    s, u, ld, v, ld, &rank);
            else
                info = API_SUFFIX(LAPACKE_dgesvdq_work)(
                    layout, 'A', 'N', 'N', 'A', 'A', m, n, a, ld,
                    s, u, ld, v, ld, &rank, iwork, n,
                    work, 12, rwork, 2);

            lapacke_test_check("dgesvdq", variant, info, 0);
            if (info != 0) continue;
            lapacke_test_check("rank", variant, rank, 2);
            lapacke_test_check("singular values", variant,
                               fabs(s[0] - 2) + fabs(s[1] - 1) < tol, 1);

            /* V is returned as V**T; allow arbitrary singular-vector signs. */
            int reconstruction_ok = 1;
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++) {
                    double re = 0;
                    for (int k = 0; k < n; k++) {
                        const int ui = l == 0 ? i + k * ld : i * ld + k;
                        const int vi = l == 0 ? k + j * ld : k * ld + j;
                        re += u[ui] * s[k] * v[vi];
                    }
                    const double expected = i == j ? i + 1 : 0;
                    reconstruction_ok &= fabs(re - expected) < tol;
                }
            lapacke_test_check("SVD reconstruction", variant,
                               reconstruction_ok, 1);

            /* Check one padding element of each output buffer. */
            const double padding[] = {a[l == 0 ? m : n], u[m], v[n]};
            int padding_ok = 1;
            for (int i = 0; i < 3; i++)
                padding_ok &= padding[i] == 17;
            lapacke_test_check("matrix padding", variant, padding_ok, 1);
        }
    }
}
