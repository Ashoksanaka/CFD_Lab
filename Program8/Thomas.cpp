#include<iostream>
#include<vector>
#include<cmath>
#include <iomanip>
#include <fstream>
#include <sstream>
#include<string>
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

void thomasAlgorithm(const vector<double>& a, const vector<double>& b,const vector<double>& c, const vector<double>& d, ostream &out) {
    size_t N = d.size();
    vector<double> f(N, 0.0);

    // Temporary vectors
    vector<double> c_star(N, 0.0);
    vector<double> d_star(N, 0.0);

    // First row
    c_star[0] = c[0] / b[0];
    d_star[0] = d[0] / b[0];

    // Forward sweep
    for (size_t i = 1; i < N; i++) {
        double m = 1.0 / (b[i] - a[i - 1] * c_star[i - 1]);
        c_star[i] = (i < N - 1 ? c[i] * m : 0.0);
        d_star[i] = (d[i] - a[i - 1] * d_star[i - 1]) * m;
    }

    // Back substitution
    f[N - 1] = d_star[N - 1];
    for (int i = (int)N - 2; i >= 0; i--) {
        f[i] = d_star[i] - c_star[i] * f[i + 1];
    }

    // Save solution
    for (size_t i = 0; i < N; i++) {
        out << f[i] << ", ";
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

    // Run Thomas Algorithm if the matrix is tridiagonal
    bool isTridiagonal = true;
    const double eps = 1e-12;
    for (int i = 0; i < n && isTridiagonal; ++i) {
        for (int j = 0; j < n; ++j) {
            if (abs(i - j) > 1 && fabs(A[i][j]) > eps) {
                isTridiagonal = false;
                break;
            }
        }
    }

    out << "\n=== Solution by Thomas Algorithm (Tridiagonal) method ===\n";
    if (isTridiagonal) {
        vector<double> a_sub(max(0, n - 1), 0.0); // sub-diagonal (a_1..a_{n-1}) maps to A[i][i-1]
        vector<double> b_main(n, 0.0);            // main diagonal
        vector<double> c_sup(max(0, n - 1), 0.0); // super-diagonal (c_0..c_{n-2}) maps to A[i][i+1]
        for (int i = 0; i < n; ++i) b_main[i] = A[i][i];
        for (int i = 0; i < n - 1; ++i) {
            a_sub[i] = A[i + 1][i];
            c_sup[i] = A[i][i + 1];
        }
        thomasAlgorithm(a_sub, b_main, c_sup, b, out);
    } else {
        out << "Matrix is not tridiagonal; skipping Thomas algorithm." << '\n';
    }

    out.flush();

    cout << "Resource usage after function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";
    // Inform the user on console only once
    cout << "Solutions saved to solutions.txt" << '\n';

    return 0;
}
