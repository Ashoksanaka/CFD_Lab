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


void gaussJordanElimination(vector<vector<double>> &a, ostream &out) {
    int n = a.size();
    int flag = 0;

    // Forward elimination to RREF
    for (int i = 0; i < n; i++) {
        // If diagonal element is 0, swap with a row below
        if (fabs(a[i][i]) < 1e-9) {
            int c = 1;
            while ((i + c) < n && fabs(a[i + c][i]) < 1e-9) c++;
            if ((i + c) == n) {
                flag = 1; // possible singularity
                break;
            }
            swap(a[i], a[i + c]);
        }

        // Make pivot = 1
        double pivot = a[i][i];
        for (int j = 0; j <= n; j++) {
            a[i][j] /= pivot;
        }

        // Eliminate other rows
        for (int j = 0; j < n; j++) {
            if (i != j) {
                double ratio = a[j][i];
                for (int k = 0; k <= n; k++) {
                    a[j][k] -= ratio * a[i][k];
                }
            }
        }
    }

    // Check consistency if needed
    if (flag == 1) {
        flag = 3; // assume no solution
        for (int i = 0; i < n; i++) {
            double sum = 0;
            for (int j = 0; j < n; j++) sum += a[i][j];
            if (fabs(sum - a[i][n]) < 1e-6) {
                flag = 2; // infinite solutions
            }
        }
    }

    if (flag == 2) {
        out << "Infinite Solutions Exist" << '\n';
    } else if (flag == 3) {
        out << "No Solution Exists" << '\n';
    } else {
        for (int i = 0; i < n; i++) {
            out << a[i][n] << ", ";
        }
        out << '\n';
    }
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

    // Run Gauss-Jordan Elimination (works on augmented matrix)
    {
        vector<vector<double>> mat = augmented; // copy since it modifies in-place
        out << "\n=== Solution by Gauss-Jordan Elimination method ===\n";
        gaussJordanElimination(mat, out);
        out << '\n';
    }
    cout << "Resource usage after function call:\n";
    printResourceUsage();
    printMemoryUsage();
    cout<<"\n";
    cout << "Solutions saved to solutions.txt" << '\n';
    return 0;
}