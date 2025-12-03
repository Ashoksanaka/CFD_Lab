#include <iostream> // Allows printing messages to the screen
#include <vector>   // Lets us use dynamic arrays (lists) of numbers
#include <fstream>  // Lets us read from and write to files
#include <sstream>  // Helps convert a line of text into words/numbers
#include <string>   // Text type
#include <iomanip> // For std::setprecision (control decimal places)
#include <cmath>   // For std::abs (absolute value) and other math
#include <stdexcept> // For std::runtime_error (reporting errors)
#include <algorithm> // For std::swap and std::max (utility functions)
// Use standard library namespaces (shorten names for convenience)
using std::vector;
using std::string;
using std::cout;
using std::cerr;
using std::endl;

/**
 * @brief Solves a system of linear equations Ax = b using Gaussian Elimination
 * with partial pivoting.
 * @param n The number of equations (and variables).
 * @param A A (n x n) matrix of coefficients, passed by value as it will be modified.
 * @param b A (n x 1) vector of constants, passed by value as it will be modified.
 * @return A vector 'x' containing the solution.
 * @throws std::runtime_error if the matrix is singular.
 */
vector<double> gaussElimination(int n, vector<vector<double>> A, vector<double> b) {
    // Solve linear system Ax = b using Gaussian Elimination with pivoting
    // 1. Forward Elimination (with Partial Pivoting)
    for (int i = 0; i < n; ++i) {
        // Step 1a: Find the best row (largest absolute value) for stability
        // Find pivot row
        int max_row = i;
        for (int k = i + 1; k < n; ++k) {
            if (std::abs(A[k][i]) > std::abs(A[max_row][i])) {
                max_row = k;
            }
        }

        // Step 1b: Swap current row with the best pivot row
        // Swap current row (i) with pivot row (max_row)
        std::swap(A[i], A[max_row]);
        std::swap(b[i], b[max_row]);

        // If the pivot is zero (or tiny), the system can't be solved reliably
        // Check for singular matrix
        if (std::abs(A[i][i]) < 1e-12) {
            throw std::runtime_error("Matrix is singular or near-singular.");
        }

        // Step 1c: Eliminate values below the pivot to make the matrix upper-triangular
        // Eliminate column 'i' in rows below 'i'
        for (int k = i + 1; k < n; ++k) {
            // Compute how much of row i to subtract from row k
            double factor = A[k][i] / A[i][i];
            for (int j = i; j < n; ++j) {
                A[k][j] -= factor * A[i][j];
            }
            // Apply the same change to the right-hand side
            b[k] -= factor * b[i];
        }
    }

    // 2. Back Substitution
    // Now solve for unknowns starting from the last equation upwards
    vector<double> x(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0;
        for (int j = i + 1; j < n; ++j) {
            sum += A[i][j] * x[j];
        }
        // Isolate x[i] by subtracting known terms and dividing by the pivot
        x[i] = (b[i] - sum) / A[i][i];
    }

    return x;
}

/**
 * @brief Main function to solve the 1D Convection-Diffusion problem
 * using the Upwind Differencing Scheme.
 */
int main() {
    // We solve how a quantity (phi) changes along a 1D line with flow and diffusion
    const double L = 1.0;     // Total length [m]
    const double rho = 1.0;   // Density [kg/m^3]
    const double Gamma = 0.1; // Diffusion coefficient [kg/m s]

    // --- 2. Read Inputs from File ---
    string filename = "input.txt";
    double phi_0 = 0.0, phi_L = 0.0, u = 0.0;
    int n = 0; // number_of_cells

    std::ifstream infile(filename); // Open the input file
    if (!infile.is_open()) {
        cerr << "Error: Could not open input file '" << filename << "'" << endl;
        return 1;
    }

    string line;
    while (std::getline(infile, line)) {
        // Skip empty lines or comments
        if (line.empty() || line[0] == '#') {
            continue;
        }

        std::stringstream ss(line);
        string key, eq;
        double val;
        
        if (ss >> key >> eq >> val && eq == "=") {
            if (key == "phi_0") phi_0 = val;
            else if (key == "phi_L") phi_L = val;
            else if (key == "number_of_cells") n = static_cast<int>(val);
            else if (key == "u") u = val;
        }
    }
    infile.close();

    if (n <= 0) {
        cerr << "Error: 'number_of_cells' must be a positive integer." << endl;
        return 1;
    }
    if (u < 0) {
         cerr << "Warning: This implementation is derived for u > 0 (west-to-east flow)." << endl;
         // The UDS logic would need to be flipped if u < 0.
    }

    // Open output file
    std::ofstream outfile("output.txt");
    if (!outfile.is_open()) {
        cerr << "Warning: Could not open output file 'output.txt', writing to console only." << endl;
    }
    
    // Helper lambda to write to both console and file
    auto writeOutput = [&](const std::string& text) {
        cout << text;
        if (outfile.is_open()) {
            outfile << text;
        }
    };
    writeOutput("Parameters Loaded:\n");
    std::ostringstream oss; // Helper to build formatted lines of text
    oss << "  phi_0 = " << phi_0 << ", phi_L = " << phi_L << "\n";
    writeOutput(oss.str());
    oss.str("");
    oss << "  N_cells = " << n << ", u = " << u << " m/s\n";
    writeOutput(oss.str());
    writeOutput("------------------------------------------\n");


    // --- 3. Calculate Discretization Parameters ---
    const double dx = L / n;                // Cell width (size of each segment)
    const double D_internal = Gamma / dx;     // Diffusive conductance (internal faces)
    const double D_boundary = Gamma / (dx / 2.0); // Diffusive conductance (boundary faces)
    const double F = rho * u;               // Convective flux (constant, F_e = F_w = F)

    // --- 4. Build the A matrix and b vector ---
    vector<vector<double>> A(n, vector<double>(n, 0.0)); // Coefficient matrix
    vector<double> b(n, 0.0);                            // Right-hand side vector

    for (int i = 0; i < n; ++i) { // Loop over all cells to assemble equations
        // These are the coefficients based on the UDS derivation for u > 0
        // (F_e*phi_e - F_w*phi_w) approx (F*phi_P - F*phi_W)
        
        double Fe = F, Fw = F; // Convection at east and west faces
        double De = (i == n - 1) ? D_boundary : D_internal; // Diffusion east
        double Dw = (i == 0) ? D_boundary : D_internal;     // Diffusion west

        // General equation: (Fe*phi_e - De*(phi_E - phi_P)) - (Fw*phi_w - Dw*(phi_P - phi_W)) = 0
        // UDS (u>0):       (Fe*phi_P - De*(phi_E - phi_P)) - (Fw*phi_W - Dw*(phi_P - phi_W)) = 0
        // Rearranged:      -(Fw + Dw)*phi_W + (Fe + De + Dw)*phi_P - De*phi_E = 0
        
        double aW = -(Fw + Dw);     // Coefficient of west neighbor
        double aP = (Fe + De + Dw); // Coefficient of current cell
        double aE = -De;            // Coefficient of east neighbor

        if (i == 0) {
            // Node 1 (West Boundary)
            // -(Fw + Dw)*phi_A + (Fe + De + Dw)*phi_1 - De*phi_2 = 0
            // (Fe + De + Dw)*phi_1 - De*phi_2 = (Fw + Dw)*phi_A
            A[i][i] = aP;                 // Main diagonal entry
            A[i][i+1] = aE;               // East neighbor entry
            b[i] = (Fw + Dw) * phi_0;     // Move known left boundary into b
        } 
        else if (i == n - 1) {
            // Node N (East Boundary)
            // -(Fw + Dw)*phi_N-1 + (Fe + De + Dw)*phi_N - De*phi_B = 0
            // -(Fw + Dw)*phi_N-1 + (Fe + De + Dw)*phi_N = De*phi_B
            A[i][i-1] = aW;            // West neighbor entry
            A[i][i] = aP;              // Main diagonal entry
            b[i] = De * phi_L;         // Move known right boundary into b
        }
        else {
            // Internal Nodes
            A[i][i-1] = aW;           // West neighbor entry
            A[i][i] = aP;             // Main diagonal entry
            A[i][i+1] = aE;           // East neighbor entry
            b[i] = 0.0;               // No source term
        }
    }

    // --- 5. Solve the System Ax = b ---
    try {
        vector<double> phi = gaussElimination(n, A, b); // Solve for phi

        // --- 6. Print the Results ---
        writeOutput("Solution:\n");
        
        // Set precision for both console and file
        cout << std::fixed << std::setprecision(4);
        if (outfile.is_open()) {
            outfile << std::fixed << std::setprecision(4);
        }
        
        for (int i = 0; i < n; ++i) {
            oss.str("");
            oss << "  phi_" << (i + 1) << " = " << phi[i] << "\n";
            writeOutput(oss.str());
        }
    } catch (const std::runtime_error& e) {
        cerr << "Error during solution: " << e.what() << endl;
        if (outfile.is_open()) {
            outfile.close();
        }
        return 1;
    }

    // Close the output file
    if (outfile.is_open()) {
        outfile.close();
    }

    return 0;
}
