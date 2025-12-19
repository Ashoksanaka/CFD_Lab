#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <string>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <numeric>
#include <functional>
#include <memory>
#include <map>

namespace UpwindSolver {

/**
 * @brief Solves a system of linear equations Ax = b using Gaussian Elimination
 * with partial pivoting.
 * @param n The number of equations (and variables).
 * @param A A (n x n) matrix of coefficients, passed by value as it will be modified.
 * @param b A (n x 1) vector of constants, passed by value as it will be modified.
 * @return A vector 'x' containing the solution.
 * @throws std::runtime_error if the matrix is singular.
 */
std::vector<double> gaussElimination(int n, std::vector<std::vector<double>> A, std::vector<double> b) {
    // Solve linear system Ax = b using Gaussian Elimination with pivoting
    // 1. Forward Elimination (with Partial Pivoting)
    for (int i = 0; i < n; ++i) {
        // Step 1a: Find the best row (largest absolute value) for stability using STL algorithm
        std::vector<int> search_range(n - i);
        std::iota(search_range.begin(), search_range.end(), i);
        
        auto max_it = std::max_element(
            search_range.begin(),
            search_range.end(),
            [&A, i](int row1, int row2) {
                return std::abs(A[row1][i]) < std::abs(A[row2][i]);
            }
        );
        int max_row = *max_it;

        // Step 1b: Swap current row with the best pivot row
        std::swap(A[i], A[max_row]);
        std::swap(b[i], b[max_row]);

        // If the pivot is zero (or tiny), the system can't be solved reliably
        // Check for singular matrix (inverted condition)
        if (!(std::abs(A[i][i]) >= 1e-12)) {
            throw std::runtime_error("Matrix is singular or near-singular.");
        }

        // Step 1c: Eliminate values below the pivot to make the matrix upper-triangular
        // Use STL algorithm for elimination
        std::vector<int> elimination_rows(n - i - 1);
        std::iota(elimination_rows.begin(), elimination_rows.end(), i + 1);
        
        std::for_each(
            elimination_rows.begin(),
            elimination_rows.end(),
            [&A, &b, i](int k) {
                double factor = A[k][i] / A[i][i];
                std::transform(
                    A[i].begin() + i,
                    A[i].end(),
                    A[k].begin() + i,
                    A[k].begin() + i,
                    [factor](double a_i, double a_k) {
                        return a_k - factor * a_i;
                    }
                );
                b[k] -= factor * b[i];
            }
        );
    }

    // 2. Back Substitution using STL algorithms
    std::vector<double> x(n);
    for (int i = n - 1; i >= 0; --i) {
        // Create index range for accumulation using iota
        std::vector<int> j_indices(n - i - 1);
        if (i + 1 < n) {
            std::iota(j_indices.begin(), j_indices.end(), i + 1);
        }
        
        // Use std::accumulate for sum calculation
        double sum = std::accumulate(
            j_indices.begin(),
            j_indices.end(),
            0.0,
            [&A, &x, i](double acc, int j) {
                return acc + A[i][j] * x[j];
            }
        );
        x[i] = (b[i] - sum) / A[i][i];
    }

    return x;
}

/**
 * @brief Class to encapsulate the Upwind Differencing Scheme solver
 */
class UpwindDifferencingSolver {
private:
    double L;
    double rho;
    double Gamma;
    double phi_0;
    double phi_L;
    double u;
    int n;
    
    std::unique_ptr<std::ifstream> input_file;
    std::unique_ptr<std::ofstream> output_file;
    
    // Lookup table for input parameter parsing
    std::map<std::string, std::function<void(double)>> parameter_handlers;
    
    void initializeParameterHandlers() {
        parameter_handlers["phi_0"] = [this](double val) { this->phi_0 = val; };
        parameter_handlers["phi_L"] = [this](double val) { this->phi_L = val; };
        parameter_handlers["number_of_cells"] = [this](double val) { 
            this->n = static_cast<int>(val); 
        };
        parameter_handlers["u"] = [this](double val) { this->u = val; };
    }
    
    bool readInputFile(const std::string& filename) {
        input_file = std::make_unique<std::ifstream>(filename);
        if (!input_file->is_open()) {
            std::cerr << "Error: Could not open input file '" << filename << "'" << std::endl;
            return false;
        }
        
        std::string line;
        while (std::getline(*input_file, line)) {
            // Skip empty lines or comments (inverted condition)
            if (line.empty() || line[0] == '#') {
                continue;
            }
            
            std::stringstream ss(line);
            std::string key, eq;
            double val;
            
            if (ss >> key >> eq >> val && eq == "=") {
                auto it = parameter_handlers.find(key);
                if (it != parameter_handlers.end()) {
                    it->second(val);
                }
            }
        }
        input_file->close();
        return true;
    }
    
    void writeOutput(const std::string& text) const {
        std::cout << text;
        if (output_file && output_file->is_open()) {
            *output_file << text;
        }
    }
    
    void assembleSystem(std::vector<std::vector<double>>& A, std::vector<double>& b) const {
        const double dx = L / n;
        const double D_internal = Gamma / dx;
        const double D_boundary = Gamma / (dx / 2.0);
        const double F = rho * u;
        
        // Use STL algorithm to initialize matrix
        std::fill(A.begin(), A.end(), std::vector<double>(n, 0.0));
        std::fill(b.begin(), b.end(), 0.0);
        
        // Use function pointer map for node type handling
        using NodeHandler = std::function<void(int, std::vector<std::vector<double>>&, std::vector<double>&, 
                                               double, double, double, double, double, double, double)>;
        
        NodeHandler handleWestBoundary = [this](int i, std::vector<std::vector<double>>& A, std::vector<double>& b,
                                                double aP, double aE, double Fw, double Dw, double, double, double, double) {
            A[i][i] = aP;
            A[i][i+1] = aE;
            b[i] = (Fw + Dw) * this->phi_0;
        };
        
        NodeHandler handleEastBoundary = [this](int i, std::vector<std::vector<double>>& A, std::vector<double>& b,
                                                double aP, double, double, double, double aW, double De, double, double) {
            A[i][i-1] = aW;
            A[i][i] = aP;
            b[i] = De * this->phi_L;
        };
        
        NodeHandler handleInternal = [](int i, std::vector<std::vector<double>>& A, std::vector<double>& b,
                                       double aP, double aE, double, double, double aW, double, double, double) {
            A[i][i-1] = aW;
            A[i][i] = aP;
            A[i][i+1] = aE;
            b[i] = 0.0;
        };
        
        // Use STL algorithm to iterate over cells
        std::vector<int> cell_indices(n);
        std::iota(cell_indices.begin(), cell_indices.end(), 0);
        
        std::for_each(cell_indices.begin(), cell_indices.end(), [&](int i) {
            double Fe = F, Fw = F;
            double De = (i == n - 1) ? D_boundary : D_internal;
            double Dw = (i == 0) ? D_boundary : D_internal;
            
            double aW = -(Fw + Dw);
            double aP = (Fe + De + Dw);
            double aE = -De;
            
            // Convert if-else chain to switch-like behavior using function map
            switch (i == 0 ? 0 : (i == n - 1 ? 1 : 2)) {
                case 0: // West Boundary
                    handleWestBoundary(i, A, b, aP, aE, Fw, Dw, aW, De, Fe, F);
                    break;
                case 1: // East Boundary
                    handleEastBoundary(i, A, b, aP, aE, Fw, Dw, aW, De, Fe, F);
                    break;
                case 2: // Internal Nodes
                    handleInternal(i, A, b, aP, aE, Fw, Dw, aW, De, Fe, F);
                    break;
            }
        });
    }
    
public:
    UpwindDifferencingSolver() : L(1.0), rho(1.0), Gamma(0.1), phi_0(0.0), phi_L(0.0), u(0.0), n(0) {
        initializeParameterHandlers();
    }
    
    int solve() {
        // Read Inputs from File
        std::string filename = "input.txt";
        if (!readInputFile(filename)) {
            return 1;
        }
        
        if (n <= 0) {
            std::cerr << "Error: 'number_of_cells' must be a positive integer." << std::endl;
            return 1;
        }
        
        // Inverted condition check
        if (!(u >= 0)) {
            std::cerr << "Warning: This implementation is derived for u > 0 (west-to-east flow)." << std::endl;
        }
        
        // Open output file using smart pointer
        output_file = std::make_unique<std::ofstream>("output.txt");
        if (!output_file->is_open()) {
            std::cerr << "Warning: Could not open output file 'output.txt', writing to console only." << std::endl;
        }
        
        writeOutput("Parameters Loaded:\n");
        std::ostringstream oss;
        oss << "  phi_0 = " << phi_0 << ", phi_L = " << phi_L << "\n";
        writeOutput(oss.str());
        oss.str("");
        oss << "  N_cells = " << n << ", u = " << u << " m/s\n";
        writeOutput(oss.str());
        writeOutput("------------------------------------------\n");
        
        // Build the A matrix and b vector
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
        std::vector<double> b(n, 0.0);
        assembleSystem(A, b);
        
        // Solve the System Ax = b
        try {
            std::vector<double> phi = gaussElimination(n, A, b);
            
            // Print the Results using STL algorithm
            writeOutput("Solution:\n");
            
            std::cout << std::fixed << std::setprecision(4);
            if (output_file && output_file->is_open()) {
                *output_file << std::fixed << std::setprecision(4);
            }
            
            // Use STL algorithm for output
            std::vector<int> indices(n);
            std::iota(indices.begin(), indices.end(), 0);
            std::for_each(indices.begin(), indices.end(), [&](int i) {
                oss.str("");
                oss << "  phi_" << (i + 1) << " = " << phi[i] << "\n";
                writeOutput(oss.str());
            });
        } catch (const std::runtime_error& e) {
            std::cerr << "Error during solution: " << e.what() << std::endl;
            if (output_file && output_file->is_open()) {
                output_file->close();
            }
            return 1;
        }
        
        // Close the output file
        if (output_file && output_file->is_open()) {
            output_file->close();
        }
        
        return 0;
    }
};

} // namespace UpwindSolver

/**
 * @brief Main function to solve the 1D Convection-Diffusion problem
 * using the Upwind Differencing Scheme.
 */
int main() {
    UpwindSolver::UpwindDifferencingSolver solver;
    return solver.solve();
}
