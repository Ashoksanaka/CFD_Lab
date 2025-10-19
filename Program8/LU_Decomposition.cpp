#include<iostream>
#include<vector>
#include<cmath>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <sys/resource.h>
#include <unistd.h>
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

void luDecomposition(vector<vector<double>> A, vector<double> b, ostream &out) {
    int N = A.size();
    vector<vector<double>> L(N, vector<double>(N, 0.0));
    vector<vector<double>> U(N, vector<double>(N, 0.0));

    // Decompose A into L and U
    for (int i = 0; i < N; i++) {
        // Upper Triangular
        for (int k = i; k < N; k++) {
            double sum = 0.0;
            for (int j = 0; j < i; j++)
                sum += (L[i][j] * U[j][k]);
            U[i][k] = A[i][k] - sum;
        }

        // Lower Triangular
        for (int k = i; k < N; k++) {
            if (i == k)
                L[i][i] = 1.0; // Diagonal as 1
            else {
                double sum = 0.0;
                for (int j = 0; j < i; j++)
                    sum += (L[k][j] * U[j][i]);
                L[k][i] = (A[k][i] - sum) / U[i][i];
            }
        }
    }

    // Solve Ly = b (Forward Substitution)
    vector<double> y(N, 0.0);
    for (int i = 0; i < N; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++)
            y[i] -= L[i][j] * y[j];
        // since L[i][i] = 1
    }

    // Solve Ux = y (Back Substitution)
    vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < N; j++)
            x[i] -= U[i][j] * x[j];
        x[i] /= U[i][i];
    }

    // Save solution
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


    // Run LU Decomposition
    out << "\n=== Solution by LU Decomposition method ===\n";
    luDecomposition(A, b, out);
    out << '\n';
    cout << "Resource usage after function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";
    cout << "Solutions saved to solutions.txt" << '\n';
    return 0;
}