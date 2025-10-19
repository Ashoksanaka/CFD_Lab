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

void gaussElimination(vector<vector<double>> &mat, ostream &out) {
    int N = mat.size();

    // Forward Elimination
    for (int k = 0; k < N; k++) {
        // Find pivot row
        int i_max = k;
        double v_max = fabs(mat[i_max][k]);
        for (int i = k + 1; i < N; i++) {
            if (fabs(mat[i][k]) > v_max) {
                v_max = fabs(mat[i][k]);
                i_max = i;
            }
        }

        // Check for singular matrix
        if (fabs(mat[i_max][k]) < 1e-9) {
            out << "Singular Matrix: No unique solution." << '\n';
            return;
        }

        // Swap pivot row if needed
        if (i_max != k) {
            swap(mat[k], mat[i_max]);
        }

        // Eliminate entries below pivot
        for (int i = k + 1; i < N; i++) {
            double f = mat[i][k] / mat[k][k];
            for (int j = k; j <= N; j++) {
                mat[i][j] -= mat[k][j] * f;
            }
        }
    }

    // Back Substitution
    vector<double> x(N);
    for (int i = N - 1; i >= 0; i--) {
        x[i] = mat[i][N];
        for (int j = i + 1; j < N; j++) {
            x[i] -= mat[i][j] * x[j];
        }
        x[i] /= mat[i][i];
    }

    // Save solution
    for (int i = 0; i < N; i++) {
        out << x[i] << ", ";
    }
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

    // Run Gauss Elimination (works on augmented matrix)
    {
        vector<vector<double>> mat = augmented; // copy since it modifies in-place
        out << "\n=== Solution by Gaussian Elimination method ===\n";
        gaussElimination(mat, out);
        out << '\n';
    }
    cout << "Resource usage after function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";
    cout << "Solutions saved to solutions.txt" << '\n';
    return 0;
}