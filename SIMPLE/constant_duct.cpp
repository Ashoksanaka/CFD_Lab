#include <cstdio>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <iomanip>

#define MAXN 200   /* maximum number of velocity faces */

int main() {
    int N;
    float d, u_in, p_out, tol;
    int maxIter;

    /* Read parameters from input file */
    std::ifstream infile("input_constant.txt");
    if (!infile.is_open()) {
        fprintf(stderr, "Error: Cannot open input file 'input_constant.txt'\n");
        return 1;
    }

    std::string line;
    while (std::getline(infile, line)) {
        if (line.empty() || line[0] == '#') continue;
        
        std::istringstream iss(line);
        std::string key, equals;
        float val;
        
        if (iss >> key >> equals >> val && equals == "=") {
            if (key == "number_of_velocity_faces") N = static_cast<int>(val);
            else if (key == "d") d = val;
            else if (key == "u_in") u_in = val;
            else if (key == "p_out") p_out = val;
            else if (key == "tolerance") tol = val;
            else if (key == "max_iterations") maxIter = static_cast<int>(val);
        }
    }
    infile.close();

    if (N < 3 || N > MAXN) {
        fprintf(stderr, "Error: N must be between 3 and %d.\n", MAXN);
        return 1;
    }

    /* Open output file */
    std::ofstream outfile("output_constant.txt");
    if (!outfile.is_open()) {
        fprintf(stderr, "Error: Cannot open output file 'output_constant.txt'\n");
        return 1;
    }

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

    float diff = 1.0f;
    int iter = 0;

    int K = N - 1;  /* number of unknown p' values (last one is zero) */

    outfile << "Starting SIMPLE iterations...\n\n";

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

        outfile << "Iter " << std::setw(4) << iter << ": max Δu = " 
                << std::scientific << std::setprecision(6) << diff << "\n";
    }

    outfile << "\nConverged in " << iter << " iterations.\n\n";

    outfile << "Final velocities:\n";
    outfile << std::fixed << std::setprecision(6);
    for (int i = 1; i <= N; i++)
        outfile << "u[" << i << "] = " << u[i] << "\n";

    outfile << "\nFinal pressures:\n";
    for (int i = 0; i < N; i++)
        outfile << "p[" << i << "] = " << p[i] << "\n";

    outfile.close();
    return 0;
}

