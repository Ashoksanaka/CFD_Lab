/*
 * Heat Diffusion Solver - CFD Lab Assignment
 * 
 * This program solves the 1D steady-state heat diffusion equation:
 * d²T/dx² + q/k = 0
 * 
 * Where:
 * - T is temperature (°C)
 * - x is position (m)
 * - q is heat generation rate (W/m³)
 * - k is thermal conductivity (W/m.K)
 * 
 * The problem involves a slab of material with:
 * - Known thickness (L)
 * - Fixed temperatures at both ends (T_A and T_B)
 * - Uniform heat generation throughout the material
 * 
 * The solution uses the Finite Difference Method (FDM) to discretize
 * the differential equation into a system of linear equations,
 * which is then solved using Gauss-Jordan elimination.
 */

#include <iostream>    // For input/output operations (cout, cin, cerr)
#include <vector>      // For dynamic arrays (matrices and vectors)
#include <fstream>     // For file input/output operations
#include <sstream>     // For string stream operations (parsing)
#include <cmath>       // For mathematical functions (fabs, etc.)
#include <iomanip>     // For output formatting (setprecision, setw)

using namespace std;   // Using standard namespace to avoid std:: prefix

/*
 * HeatDiffusionSolver Class
 * 
 * This class encapsulates all the data and methods needed to solve
 * the 1D heat diffusion problem using finite difference method.
 */
class HeatDiffusionSolver {
private:
    // Physical parameters of the problem
    double L;           // Thickness of the slab (m) - distance between boundaries
    double k;           // Thermal conductivity (W/m.K) - material property
    double q;           // Heat generation rate (W/m³) - internal heat source
    double T_A, T_B;    // Boundary temperatures (°C) - fixed temperatures at ends
    
    // Numerical discretization parameters
    int num_nodes;      // Number of grid points/nodes in the domain
    double dx;          // Grid spacing (m) - distance between adjacent nodes
    
    // Linear system components (Ax = b)
    vector<vector<double>> A;  // Coefficient matrix - contains thermal conductivities
    vector<double> b;          // Right-hand side vector - contains heat sources and boundary conditions
    vector<double> T;          // Temperature solution vector - unknown temperatures at each node
    
public:
    /*
     * readParameters() - Reads input parameters from a text file
     * 
     * Expected file format:
     * Thickness = value (in cm, will be converted to m)
     * thermal_conductivity = value (in W/m.K)
     * Uniform_Heat_Generation = value (in kW/m³, will be converted to W/m³)
     * Temperature_A = value (in °C)
     * Temperature_B = value (in °C)
     * Number_of_nodes = value (integer)
     * 
     * Returns true if successful, false if file cannot be opened or invalid data
     */
    bool readParameters(const string& filename) {
        // Open the input file
        ifstream file(filename);
        if (!file.is_open()) {
            cerr << "Error: Cannot open input file " << filename << endl;
            return false;
        }
        
        // Read file line by line
        string line;
        while (getline(file, line)) {
            // Parse each line using stringstream
            stringstream ss(line);
            string key;
            ss >> key;  // Read the parameter name
            
            // Check each parameter and read its value
            if (key == "Thickness") {
                string equals;  // Skip the "=" symbol
                ss >> equals >> L;
                L /= 100.0; // Convert from cm to meters (SI unit)
            }
            else if (key == "thermal_conductivity") {
                string equals;
                ss >> equals >> k;
                // Already in correct units (W/m.K)
            }
            else if (key == "Uniform_Heat_Generation") {
                string equals;
                ss >> equals >> q;
                q *= 1000.0; // Convert from kW/m³ to W/m³ (SI unit)
            }
            else if (key == "Temperature_A") {
                string equals;
                ss >> equals >> T_A;
                // Temperature in °C (can be kept as is)
            }
            else if (key == "Temperature_B") {
                string equals;
                ss >> equals >> T_B;
                // Temperature in °C (can be kept as is)
            }
            else if (key == "Number_of_nodes") {
                string equals;
                ss >> equals >> num_nodes;
                // Number of grid points for discretization
            }
        }
        
        file.close();
        
        // Validate input parameters
        if (num_nodes < 2) {
            cerr << "Error: Number of nodes must be at least 2" << endl;
            return false;
        }
        
        // Calculate grid spacing (distance between adjacent nodes)
        // Total domain length divided by number of intervals
        dx = L / num_nodes;
        
        // Display read parameters for verification
        cout << "Parameters read successfully:" << endl;
        cout << "L = " << L << " m" << endl;
        cout << "k = " << k << " W/m.K" << endl;
        cout << "q = " << q << " W/m³" << endl;
        cout << "T_A = " << T_A << " °C" << endl;
        cout << "T_B = " << T_B << " °C" << endl;
        cout << "Number of nodes = " << num_nodes << endl;
        cout << "dx = " << dx << " m" << endl;
        
        return true;
    }
    
    /*
     * buildSystem() - Constructs the linear system Ax = b using Finite Difference Method
     * 
     * The heat diffusion equation d²T/dx² + q/k = 0 is discretized using
     * central difference approximation for the second derivative:
     * 
     * d²T/dx² ≈ (T[i-1] - 2*T[i] + T[i+1]) / dx²
     * 
     * This leads to the finite difference equation:
     * (T[i-1] - 2*T[i] + T[i+1]) / dx² + q/k = 0
     * 
     * Rearranging: T[i-1] - 2*T[i] + T[i+1] = -q*dx²/k
     * 
     * For boundary conditions, we use the fact that heat flux at boundary
     * equals the heat generation in the control volume.
     */
    void buildSystem() {
        // Initialize matrices and vectors
        A.resize(num_nodes, vector<double>(num_nodes, 0.0));  // Coefficient matrix
        b.resize(num_nodes, 0.0);                             // Right-hand side vector
        
        // Define geometric and thermal parameters
        double area = 1.0;        // Unit area in y-z plane (1D problem)
        double kAdx = k * area / dx;  // Thermal conductance between nodes
        double source_term = q * area * dx;  // Heat generation in each control volume
        
        // WEST BOUNDARY NODE (Node 1)
        // Boundary condition: Fixed temperature T_A
        // The boundary node equation accounts for heat flux from boundary
        A[0][0] = 3.0 * kAdx;  // Coefficient of T[0] (aP - principal coefficient)
        if (num_nodes > 1) {
            A[0][1] = -kAdx;    // Coefficient of T[1] (aE - east coefficient)
        }
        // Right-hand side includes heat generation and boundary temperature effect
        b[0] = source_term + 2.0 * kAdx * T_A;
        
        // INTERNAL NODES (Nodes 2, 3, ..., num_nodes-1)
        // Standard finite difference equation for internal nodes
        for (int i = 1; i < num_nodes - 1; i++) {
            A[i][i-1] = -kAdx;    // Coefficient of T[i-1] (aW - west coefficient)
            A[i][i] = 2.0 * kAdx; // Coefficient of T[i] (aP - principal coefficient)
            A[i][i+1] = -kAdx;    // Coefficient of T[i+1] (aE - east coefficient)
            b[i] = source_term;    // Heat generation term
        }
        
        // EAST BOUNDARY NODE (Node num_nodes)
        // Boundary condition: Fixed temperature T_B
        // Similar to west boundary but with T_B
        if (num_nodes > 1) {
            A[num_nodes-1][num_nodes-2] = -kAdx;  // Coefficient of T[num_nodes-2] (aW)
        }
        A[num_nodes-1][num_nodes-1] = 3.0 * kAdx;  // Coefficient of T[num_nodes-1] (aP)
        b[num_nodes-1] = source_term + 2.0 * kAdx * T_B;  // Heat generation + boundary effect
    }
    
    /*
     * displaySystem() - Displays the coefficient matrix and right-hand side vector
     * 
     * This function is useful for debugging and understanding the linear system.
     * It shows the complete matrix equation Ax = b in a readable format.
     * 
     * Note: This function is commented out in main() to avoid cluttering output,
     * but can be uncommented for debugging purposes.
     */
    void displaySystem() {
        cout << "\n=== Linear System ===" << endl;
        cout << "Coefficient Matrix A:" << endl;
        // Display each row of the matrix with corresponding right-hand side value
        for (int i = 0; i < num_nodes; i++) {
            for (int j = 0; j < num_nodes; j++) {
                cout << setw(8) << A[i][j] << " ";  // Format matrix elements
            }
            cout << " | " << b[i] << endl;  // Show corresponding RHS value
        }
    }
    
    /*
     * solveGaussJordan() - Solves the linear system Ax = b using Gauss-Jordan elimination
     * 
     * Gauss-Jordan elimination is a method to solve systems of linear equations.
     * It transforms the coefficient matrix into reduced row echelon form (RREF).
     * 
     * Algorithm steps:
     * 1. Create augmented matrix [A|b]
     * 2. For each pivot position:
     *    a. Find the row with maximum element in current column (partial pivoting)
     *    b. Swap rows if necessary
     *    c. Make pivot element equal to 1
     *    d. Eliminate all other elements in the pivot column
     * 3. Extract solution from the last column
     * 
     * Returns true if successful, false if matrix is singular (no unique solution)
     */
    bool solveGaussJordan() {
        int n = num_nodes;  // System size
        // Create augmented matrix [A|b] with n rows and n+1 columns
        vector<vector<double>> augmented(n, vector<double>(n + 1, 0.0));
        
        // Step 1: Create augmented matrix [A|b]
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                augmented[i][j] = A[i][j];  // Copy coefficient matrix
            }
            augmented[i][n] = b[i];  // Copy right-hand side vector
        }
        
        // Step 2: Gauss-Jordan elimination with partial pivoting
        for (int pivot = 0; pivot < n; pivot++) {
            // Step 2a: Find the row with maximum element in current column (partial pivoting)
            int max_row = pivot;
            double max_val = fabs(augmented[pivot][pivot]);
            
            // Search for the largest element in the pivot column
            for (int row = pivot + 1; row < n; row++) {
                if (fabs(augmented[row][pivot]) > max_val) {
                    max_val = fabs(augmented[row][pivot]);
                    max_row = row;
                }
            }
            
            // Step 2b: Swap rows if necessary (partial pivoting for numerical stability)
            if (max_row != pivot) {
                swap(augmented[pivot], augmented[max_row]);
            }
            
            // Check for singular matrix (zero pivot)
            if (fabs(augmented[pivot][pivot]) < 1e-12) {
                cerr << "Error: Singular matrix detected!" << endl;
                return false;
            }
            
            // Step 2c: Make pivot element equal to 1
            double pivot_val = augmented[pivot][pivot];
            for (int col = pivot; col <= n; col++) {
                augmented[pivot][col] /= pivot_val;
            }
            
            // Step 2d: Eliminate other rows (make all other elements in pivot column zero)
            for (int row = 0; row < n; row++) {
                if (row != pivot) {
                    double factor = augmented[row][pivot];
                    for (int col = pivot; col <= n; col++) {
                        augmented[row][col] -= factor * augmented[pivot][col];
                    }
                }
            }
        }
        
        // Step 3: Extract solution from the last column of augmented matrix
        T.resize(n);
        for (int i = 0; i < n; i++) {
            T[i] = augmented[i][n];  // Solution is in the last column
        }
        
        return true;
    }
    
    /*
     * displayResults() - Displays the computed temperature distribution
     * 
     * This function prints the temperature at each node in a formatted manner.
     * The temperatures are displayed with 2 decimal places for clarity.
     */
    void displayResults() {
        cout << "\n=== Temperature Distribution ===" << endl;
        cout << fixed << setprecision(2);  // Set precision to 2 decimal places
        
        // Display temperature at each node
        for (int i = 0; i < num_nodes; i++) {
            cout << "T" << (i + 1) << " = " << T[i] << " °C" << endl;
        }
    }
    
    /*
     * writeResults() - Writes the complete solution to an output file
     * 
     * This function creates a comprehensive output file containing:
     * 1. Problem parameters (thickness, conductivity, heat generation, boundary conditions)
     * 2. Numerical parameters (number of nodes, grid spacing)
     * 3. Computed temperature distribution
     * 
     * The output file can be used for further analysis or verification.
     */
    void writeResults(const string& filename) {
        // Open output file for writing
        ofstream file(filename);
        if (!file.is_open()) {
            cerr << "Error: Cannot open output file " << filename << endl;
            return;
        }
        
        // Write header and problem parameters
        file << "=== CFD Heat Diffusion Solution ===" << endl;
        file << "Parameters:" << endl;
        file << "Thickness: " << L << " m" << endl;
        file << "Thermal conductivity: " << k << " W/m.K" << endl;
        file << "Heat generation: " << q << " W/m³" << endl;
        file << "Boundary T_A: " << T_A << " °C" << endl;
        file << "Boundary T_B: " << T_B << " °C" << endl;
        file << "Number of nodes: " << num_nodes << endl;
        file << endl;
        
        // Write temperature distribution
        file << "Temperature Distribution:" << endl;
        file << fixed << setprecision(2);  // Set precision for file output
        for (int i = 0; i < num_nodes; i++) {
            file << "T" << (i + 1) << " = " << T[i] << " °C" << endl;
        }
        
        file.close();
        cout << "\nResults written to " << filename << endl;
    }
};

/*
 * main() - Main function that orchestrates the entire solution process
 * 
 * This function follows the typical CFD solution workflow:
 * 1. Read input parameters from file
 * 2. Build the linear system (finite difference discretization)
 * 3. Solve the linear system (Gauss-Jordan elimination)
 * 4. Display and save results
 * 
 * Each step includes error checking to ensure robust execution.
 */
int main() {
    // Create an instance of the HeatDiffusionSolver class
    HeatDiffusionSolver solver;
    
    // Step 1: Read parameters from input file
    // The input file should contain all physical and numerical parameters
    if (!solver.readParameters("input.txt")) {
        cerr << "Failed to read parameters. Exiting..." << endl;
        return 1;  // Return error code
    }
    
    // Step 2: Build the linear system Ax = b
    // This discretizes the heat diffusion equation using finite differences
    solver.buildSystem();
    
    // Optional: Display the linear system for debugging
    // Uncomment the next line to see the coefficient matrix and RHS vector
    // solver.displaySystem();
    
    // Step 3: Solve the linear system using Gauss-Jordan elimination
    if (!solver.solveGaussJordan()) {
        cerr << "Failed to solve the linear system. Exiting..." << endl;
        return 1;  // Return error code
    }
    
    // Step 4: Display results on screen and save to file
    solver.displayResults();        // Show results in console
    solver.writeResults("output.txt");  // Save results to file
    
    cout << "\nSolution completed successfully!" << endl;
    return 0;  // Return success code
}