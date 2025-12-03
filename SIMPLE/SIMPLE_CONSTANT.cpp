#include <cstdio>
#include <cmath>

#define MAXN 200   /* maximum number of velocity faces */

int main() {
    int N;

    printf("Enter number of velocity faces N (max %d): ", MAXN);
    scanf("%d", &N);

    if (N < 3 || N > MAXN) {
        printf("N must be between 3 and %d.\n", MAXN);
        return 1;
    }

    float d = 1.0f;
    float u_in = 10.0f;
    float p_out = 0.0f;

    /* Declare all arrays statically */
    float u[MAXN + 1];     /* u[1..N] */
    float p[MAXN];         /* p[0..N-1] */
    float pc[MAXN];        /* p' */
    float a[MAXN], b[MAXN], c[MAXN], rhs[MAXN]; /* tridiagonal system */
    float pprime[MAXN];    /* solution of p' */

    /* Initial velocities */
    for (int i = 1; i <= N; i++) {
        u[i] = (i % 2 == 0) ? 8.0f : 11.0f;
    }
    u[1] = u_in;

    /* Initial pressure */
    for (int i = 0; i < N; i++)
        p[i] = 0.0f;
    p[N-1] = p_out;

    float tol = 1e-6f;
    float diff = 1.0f;
    int maxIter = 2000;
    int iter = 0;

    int K = N - 1;  /* number of unknown p' values (last one is zero) */

    printf("\nStarting SIMPLE iterations...\n");

    while (diff > tol && iter < maxIter) {
        iter++;

        /* Build tridiagonal system */
        for (int i = 0; i < K; i++) {
            if (i == 0) {
                a[i] = 0.0f;
                b[i] = 1.0f;
                c[i] = -1.0f;
            } else if (i == K - 1) {
                a[i] = -1.0f;
                b[i] = 2.0f;
                c[i] = 0.0f;
            } else {
                a[i] = -1.0f;
                b[i] = 2.0f;
                c[i] = -1.0f;
            }
        }

        /* RHS: -(u[i+1] - u[i]) */
        for (int i = 0; i < K; i++) {
            rhs[i] = -(u[i+2] - u[i+1]) / d;
        }

        /* Thomas algorithm (forward elimination) */
        for (int i = 1; i < K; i++) {
            float m = a[i] / b[i - 1];
            b[i] -= m * c[i - 1];
            rhs[i] -= m * rhs[i - 1];
        }

        /* Back substitution */
        pprime[K - 1] = rhs[K - 1] / b[K - 1];
        for (int i = K - 2; i >= 0; i--) {
            pprime[i] = (rhs[i] - c[i] * pprime[i + 1]) / b[i];
        }

        /* Build pc: last correction = 0 */
        for (int i = 0; i < K; i++) pc[i] = pprime[i];
        pc[N - 1] = 0.0f;

        /* Correct velocities */
        float diff_local = 0.0f;

        for (int i = 2; i <= N; i++) {
            float u_old = u[i];
            float up = d * (pc[i - 2] - pc[i - 1]);
            u[i] = u_old + up;

            float change = std::abs(u[i] - u_old);
            if (change > diff_local) diff_local = change;
        }

        u[1] = u_in; /* reapply BC */

        /* Update pressure */
        for (int i = 0; i < N - 1; i++)
            p[i] += pc[i];
        p[N - 1] = p_out;

        diff = diff_local;

        printf("Iter %4d: max Δu = %.6e\n", iter, diff);
    }

    printf("\nConverged in %d iterations.\n\n", iter);

    printf("Final velocities:\n");
    for (int i = 1; i <= N; i++)
        printf("u[%d] = %.6f\n", i, u[i]);

    printf("\nFinal pressures:\n");
    for (int i = 0; i < N; i++)
        printf("p[%d] = %.6f\n", i, p[i]);

    return 0;
}

