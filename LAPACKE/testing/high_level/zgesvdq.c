#include <float.h>
#include <math.h>
#include <stdio.h>

#include "lapacke_test.h"

LAPACKE_TEST(zgesvdq)
{
    enum { m = 3, n = 2, ld = 4 };
    const double tol = 64 * DBL_EPSILON;

    /* A = diag(1, 2) with a third zero row, multiplied by i.
     * Full vectors exercise all three transposed buffers; LD adds padding. */
    for (size_t l = 0; l < 2; l++) {
        const int layout = lapacke_test_layouts[l];
        for (int high = 0; high <= 1; high++) {
            lapack_complex_double a[ld * m], u[ld * m], v[ld * m];
            double s[n], rwork[10];
            lapack_complex_double work[8];
            lapack_int iwork[n], rank = -1, info;
            char variant[32];

            snprintf(variant, sizeof(variant), "%s %s",
                     lapacke_test_layout_names[l], high ? "high" : "work");
            for (int i = 0; i < ld * m; i++)
                a[i] = u[i] = v[i] = lapack_make_complex_double(17, 0);
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++)
                    a[l == 0 ? i + j * ld : i * ld + j] =
                        lapack_make_complex_double(0, 0);
            a[0] = lapack_make_complex_double(0, 1);
            a[ld + 1] = lapack_make_complex_double(0, 2);

            /* The documented workspace minima for this fixed full SVD are
             * LIWORK = 2, LCWORK = 8, LRWORK = 10. */
            if (high)
                info = API_SUFFIX(LAPACKE_zgesvdq)(
                    layout, 'A', 'N', 'N', 'A', 'A', m, n, a, ld,
                    s, u, ld, v, ld, &rank);
            else
                info = API_SUFFIX(LAPACKE_zgesvdq_work)(
                    layout, 'A', 'N', 'N', 'A', 'A', m, n, a, ld,
                    s, u, ld, v, ld, &rank, iwork, n,
                    work, 8, rwork, 10);

            lapacke_test_check("zgesvdq", variant, info, 0);
            if (info != 0) continue;
            lapacke_test_check("rank", variant, rank, 2);
            lapacke_test_check("singular values", variant,
                               fabs(s[0] - 2) + fabs(s[1] - 1) < tol, 1);

            /* V is returned as V**H; allow arbitrary singular-vector phases. */
            int reconstruction_ok = 1;
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++) {
                    double re = 0;
                    double im = 0;
                    for (int k = 0; k < n; k++) {
                        const int ui = l == 0 ? i + k * ld : i * ld + k;
                        const int vi = l == 0 ? k + j * ld : k * ld + j;
                        const double ur = lapack_complex_double_real(u[ui]);
                        const double u_im = lapack_complex_double_imag(u[ui]);
                        const double vr = lapack_complex_double_real(v[vi]);
                        const double v_im = lapack_complex_double_imag(v[vi]);
                        re += s[k] * (ur * vr - u_im * v_im);
                        im += s[k] * (ur * v_im + u_im * vr);
                    }
                    const double expected = i == j ? i + 1 : 0;
                    reconstruction_ok &= fabs(re) + fabs(im - expected) < tol;
                }
            lapacke_test_check("SVD reconstruction", variant,
                               reconstruction_ok, 1);

            /* Check one padding element of each output buffer. */
            const lapack_complex_double padding[] = {
                a[l == 0 ? m : n], u[m], v[n]};
            int padding_ok = 1;
            for (int i = 0; i < 3; i++)
                padding_ok &= lapack_complex_double_real(padding[i]) == 17 &&
                              lapack_complex_double_imag(padding[i]) == 0;
            lapacke_test_check("matrix padding", variant, padding_ok, 1);
        }
    }
}
