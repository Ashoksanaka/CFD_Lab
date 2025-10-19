#include<iostream>
#include<vector>
#include<cmath>
#include <iomanip>
#include <fstream>
#include <sys/resource.h>
#include <unistd.h>
#include <sstream>
using namespace std;

// Function to print CPU and memory usage
void printResourceUsage() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);

    cout << "User CPU time: " << usage.ru_utime.tv_sec << "s " << usage.ru_utime.tv_usec << "us\n";
    cout << "System CPU time: " << usage.ru_stime.tv_sec << "s " << usage.ru_stime.tv_usec << "us\n";
    
}

void printMemoryUsage() {
    std::ifstream statm("/proc/" + std::to_string(getpid()) + "/statm");
    if (statm.is_open()) {
        long size, resident, shared, text, lib, data, dt;
        statm >> size >> resident >> shared >> text >> lib >> data >> dt;
        statm.close();

        // Assuming page size is 4 KB
        const long pageSize = sysconf(_SC_PAGESIZE) / 1024; // Page size in KB

        // Convert pages to KB and MB
        cout << "Memory Usage:\n";
        cout << "Size: " << (size * pageSize) << " KB (" << (size * pageSize / 1024.0) << " MB)\n";
        cout << "Shared: " << (shared * pageSize) << " KB (" << (shared * pageSize / 1024.0) << " MB)\n";
    }
}

void gaussSeidel(vector<vector<double>> A, vector<double> b, ostream &out, int maxIter = 1000, double tol = 1e-6) {
    int N = A.size();
    vector<double> x(N, 0.0);  // initial guess = 0
    vector<double> x_old(N, 0.0);

    out << fixed << setprecision(6);

    for (int iter = 1; iter <= maxIter; iter++) {
        x_old = x;

        // Update each variable
        for (int i = 0; i < N; i++) {
            double sum = b[i];
            for (int j = 0; j < N; j++) {
                if (j != i)
                    sum -= A[i][j] * x[j];
            }
            x[i] = sum / A[i][i];
        }

        // Check convergence
        double err = 0.0;
        for (int i = 0; i < N; i++)
            err += fabs(x[i] - x_old[i]);

        if (err < tol) {
            out << "Converged in " << iter << " iterations." << '\n';
            for (int i = 0; i < N; i++)
                out << x[i] << ", ";
            out << '\n';
            return;
        }
    }

    out << "Did not converge within " << maxIter << " iterations." << '\n';
    out << "Last approximation:" << '\n';
    for (int i = 0; i < N; i++)
        out << x[i] << ", ";
    out << '\n';
}

int main() {

    cout << "Resource usage before function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";

    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    const string filename = "coefficients.txt";
    ifstream fin(filename);
    if (!fin.is_open()) {
        cerr << "Failed to open input file: " << filename << "\n";
        return 1;
    }

    ofstream out("solutions.txt");
    if (!out.is_open()) {
        cerr << "Failed to open output file: solutions.txt" << "\n";
        return 1;
    }

    out << fixed << setprecision(6);

    string line;
    if (!getline(fin, line)) {
        cerr << "Input file is empty or unreadable." << "\n";
        return 1;
    }

    // Read n (number of equations/unknowns)
    int n = 0;
    {
        stringstream ss(line);
        ss >> n;
    }
    if (n <= 0) {
        cerr << "Invalid number of equations: " << n << "\n";
        return 1;
    }

    // Read next n lines as augmented matrix (n x (n+1))
    vector<vector<double>> augmented;
    augmented.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (!getline(fin, line)) {
            cerr << "Expected " << n << " lines of coefficients, but reached EOF at line " << (i + 2) << "\n";
            return 1;
        }
        for (char &ch : line) if (ch == ',') ch = ' ';
        stringstream ss(line);
        vector<double> row;
        row.reserve(n + 1);
        double val;
        while (ss >> val) row.push_back(val);
        if ((int)row.size() != n + 1) {
            cerr << "Line " << (i + 2) << ": expected " << (n + 1) << " numbers, got " << row.size() << "\n";
            return 1;
        }
        augmented.push_back(std::move(row));
    }

    // Split into A (n x n) and b (n)
    vector<vector<double>> A(n, vector<double>(n, 0.0));
    vector<double> b(n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) A[i][j] = augmented[i][j];
        b[i] = augmented[i][n];
    }

    // Run Gauss-Seidel Iterative Method
    out << "\n=== Solution by Gauss-Seidel Iteration method ===\n";
    gaussSeidel(A, b, out, 5000, 1e-6);
    out << '\n';
    cout << "Resource usage after function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";
    cout << "Solutions saved to solutions.txt" << '\n';
    return 0;

}