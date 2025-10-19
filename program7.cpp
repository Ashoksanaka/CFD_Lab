#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>
#include <limits>

using namespace std;

const double TOLERANCE = 1e-9;

// Solve linear system using Gauss-Jordan elimination
bool solveLinearEquations(vector<vector<double>>& matrix, int n) {
    for (int col = 0; col < n; col++) {
        // Partial pivoting: find row with max value in current column
        int max_row = col;
        for (int row = col + 1; row < n; row++) {
            if (fabs(matrix[row][col]) > fabs(matrix[max_row][col])) {
                max_row = row;
            }
        }

        // Swap rows for better numerical stability
        if (max_row != col) {
            swap(matrix[col], matrix[max_row]);
        }

        // Check for singular matrix
        if (fabs(matrix[col][col]) < TOLERANCE) {
            cout << "\nNo unique solution exists (matrix may be singular)." << endl;
            return false;
        }

        // Normalize pivot row
        double pivot = matrix[col][col];
        for (int j = 0; j <= n; j++) {
            matrix[col][j] /= pivot;
        }

        // Eliminate current column from other rows
        for (int row = 0; row < n; row++) {
            if (row != col) {
                double factor = matrix[row][col];
                for (int j = 0; j <= n; j++) {
                    matrix[row][j] -= factor * matrix[col][j];
                }
            }
        }
    }
    return true;
}

// Display the solution in clean format
void showSolution(const vector<vector<double>>& matrix, int n) {
    cout << "\nSolution:" << endl;
    cout << "---------" << endl;
    for (int i = 0; i < n; i++) {
        cout << "x" << i + 1 << " = " << fixed << setprecision(6) << matrix[i][n] << endl;
    }
}

// Simple input validation
void checkInput(istream& input) {
    if (input.fail()) {
        input.clear();
        input.ignore(numeric_limits<streamsize>::max(), '\n');
        throw runtime_error("Invalid input - numbers only please");
    }
}

int main() {
    cout << "Linear Equation Solver" << endl;
    cout << "======================" << endl;
    
    try {
        int n;
        cout << "\nEnter number of equations: ";
        cin >> n;
        checkInput(cin);
        
        if (n <= 0) {
            throw runtime_error("Number of equations must be positive");
        }

        vector<vector<double>> equations(n, vector<double>(n + 1));

        cout << "\nEnter coefficients and constant for each equation:" << endl;
        for (int i = 0; i < n; i++) {
            cout << "Equation " << i + 1 << " (";
            for (int j = 0; j < n; j++) {
                cout << "x" << j + 1;
                if (j < n - 1) cout << " + ";
            }
            cout << " = constant): ";
            
            for (int j = 0; j <= n; j++) {
                cin >> equations[i][j];
                checkInput(cin);
            }
        }

        if (solveLinearEquations(equations, n)) {
            showSolution(equations, n);
        }

    } catch (const exception& e) {
        cerr << "\nError: " << e.what() << endl;
        return 1;
    }

    cout << "\nCalculation complete." << endl;
    return 0;
}
