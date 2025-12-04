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
    float area_base, area_coefficient;

    /* Read parameters from input file */
    std::ifstream infile("input_variable.txt");
    if (!infile.is_open()) {
        fprintf(stderr, "Error: Cannot open input file 'input_variable.txt'\n");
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
            else if (key == "area_base") area_base = val;
            else if (key == "area_coefficient") area_coefficient = val;
        }
    }
    infile.close();

    if (N < 3 || N > MAXN) {
        fprintf(stderr, "Error: N must be between 3 and %d.\n", MAXN);
        return 1;
    }

    /* Open output file */
    std::ofstream outfile("output_variable.txt");
    if (!outfile.is_open()) {
        fprintf(stderr, "Error: Cannot open output file 'output_variable.txt'\n");
        return 1;
    }

    /* Arrays */
    float u[MAXN+1];         /* u[1..N] */
    float p[MAXN];           /* p[0..N-1] */
    float pc[MAXN];          /* p' */
    float A[MAXN+1];         /* area at velocity nodes */

    float a[MAXN], b[MAXN], c[MAXN], rhs[MAXN];
    float pprime[MAXN];

    /* -------------------------------
       Define variable area duct here
       Example: linearly expanding duct
    --------------------------------*/
    for (int i = 1; i <= N; i++) {
        A[i] = area_base + area_coefficient * (i - 1);
    }

    /* Initial guessed velocities */
    for (int i = 1; i <= N; i++) {
        u[i] = (i % 2 == 0) ? 8.0f : 11.0f;
    }
    u[1] = u_in;

    /* Initial pressures */
    for (int i = 0; i < N; i++) p[i] = 0.0f;
    p[N-1] = p_out;

    /* SIMPLE iteration control */
    float diff = 1.0f;
    int iter = 0;

    int K = N - 1; /* number of unknown p' values */

    outfile << "Starting SIMPLE iterations...\n\n";

    while (diff > tol && iter < maxIter) {
        iter++;

        /* ------------------------------
           Build tridiagonal p' system
        ------------------------------ */

        for (int i = 0; i < K; i++) {
            /* Off-diagonal coefficients */
            if (i == 0) {
                a[i] = 0.0f;
                b[i] = A[2] + A[1];
                c[i] = -A[2];
            } else if (i == K-1) {
                a[i] = -A[i+1];
                b[i] = A[i+1] + A[i+2];
                c[i] = 0.0f;
            } else {
                a[i] = -A[i+1];
                b[i] = A[i+1] + A[i+2];
                c[i] = -A[i+2];
            }
        }

        /* ---------------------------------------------
           RHS = -( A[i+1] u[i+1] - A[i] u[i] ) / d
           for i = 1..N-1
        ----------------------------------------------*/
        for (int i = 0; i < K; i++) {
            float term = A[i+2] * u[i+2] - A[i+1] * u[i+1];
            rhs[i] = -term / d;
        }

        /* ------------------------------
           Thomas Algorithm
        ------------------------------*/
        for (int i = 1; i < K; i++) {
            float m = a[i] / b[i-1];
            b[i] -= m * c[i-1];
            rhs[i] -= m * rhs[i-1];
        }

        pprime[K-1] = rhs[K-1] / b[K-1];

        for (int i = K-2; i >= 0; i--) {
            pprime[i] = (rhs[i] - c[i] * pprime[i+1]) / b[i];
        }

        /* Fill p' */
        for (int i = 0; i < K; i++) pc[i] = pprime[i];
        pc[N-1] = 0.0f; /* outlet bc */

        /* ---------------------------
           Correct velocities
        ---------------------------*/
        float diff_local = 0.0f;

        for (int i = 2; i <= N; i++) {
            float u_old = u[i];
            float up = d * (pc[i-2] - pc[i-1]);
            u[i] = u_old + up;

            float change = std::abs(u[i] - u_old);
            if (change > diff_local) diff_local = change;
        }

        u[1] = u_in; /* apply inlet BC */

        /* update pressures */
        for (int i = 0; i < N-1; i++) p[i] += pc[i];
        p[N-1] = p_out;

        diff = diff_local;

        outfile << "Iter " << std::setw(4) << iter << ": max Δu = " 
                << std::scientific << std::setprecision(6) << diff << "\n";
    }

    outfile << "\nConverged in " << iter << " iterations.\n";

    outfile << "\nFinal velocities:\n";
    outfile << std::fixed << std::setprecision(6);
    for (int i = 1; i <= N; i++)
        outfile << "u[" << i << "] = " << u[i] << "\n";

    outfile << "\nFinal pressures:\n";
    for (int i = 0; i < N; i++)
        outfile << "p[" << i << "] = " << p[i] << "\n";

    outfile.close();
    return 0;
}

