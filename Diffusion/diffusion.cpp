#include <cstdio>
#include <vector>
#include <fstream>
#include <sstream>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <functional>
#include <map>
#include <string>
#include <numeric>

namespace CFD {
namespace HeatDiffusion {

class HeatDiffusionSolver {
private:
    double L;
    double k;
    double q;
    double T_A, T_B;
    
    int num_nodes;
    double dx;
    
    std::vector<std::vector<double>> A;
    std::vector<double> b;
    std::vector<double> T;
    
    using ParameterHandler = std::function<void(std::stringstream&)>;
    std::map<std::string, ParameterHandler> param_handlers;
    
    void initializeParameterHandlers() {
        param_handlers["Thickness"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> L;
            L /= 100.0;
        };
        param_handlers["thermal_conductivity"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> k;
        };
        param_handlers["Uniform_Heat_Generation"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> q;
            q *= 1000.0;
        };
        param_handlers["Temperature_A"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> T_A;
        };
        param_handlers["Temperature_B"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> T_B;
        };
        param_handlers["Number_of_nodes"] = [this](std::stringstream& ss) {
            std::string equals;
            ss >> equals >> num_nodes;
        };
    }
    
public:
    HeatDiffusionSolver() {
        initializeParameterHandlers();
    }
    
    bool readParameters(const std::string& filename) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            std::fprintf(stderr, "Error: Cannot open input file %s\n", filename.c_str());
            return false;
        }
        
        std::string line;
        while (std::getline(file, line)) {
            std::stringstream ss(line);
            std::string key;
            ss >> key;
            
            auto handler_it = param_handlers.find(key);
            if (handler_it != param_handlers.end()) {
                handler_it->second(ss);
            }
        }
        
        file.close();
        
        if (num_nodes >= 2) {
            dx = L / num_nodes;
            
            std::printf("Parameters read successfully:\n");
            std::printf("L = %.6f m\n", L);
            std::printf("k = %.6f W/m.K\n", k);
            std::printf("q = %.6f W/m³\n", q);
            std::printf("T_A = %.6f °C\n", T_A);
            std::printf("T_B = %.6f °C\n", T_B);
            std::printf("Number of nodes = %d\n", num_nodes);
            std::printf("dx = %.6f m\n", dx);
            
            return true;
        } else {
            std::fprintf(stderr, "Error: Number of nodes must be at least 2\n");
            return false;
        }
    }
    
    void buildSystem() {
        A.resize(num_nodes, std::vector<double>(num_nodes, 0.0));
        b.resize(num_nodes, 0.0);
        
        double area = 1.0;
        double kAdx = k * area / dx;
        double source_term = q * area * dx;
        
        A[0][0] = 3.0 * kAdx;
        if (num_nodes <= 1) {
            // Single node case - no off-diagonal needed
        } else {
            A[0][1] = -kAdx;
        }
        b[0] = source_term + 2.0 * kAdx * T_A;
        
        std::vector<int> interior_indices;
        for (int i = 1; i < num_nodes - 1; ++i) {
            interior_indices.push_back(i);
        }
        
        std::for_each(interior_indices.begin(), interior_indices.end(),
            [this, kAdx, source_term](int i) {
                A[i][i-1] = -kAdx;
                A[i][i] = 2.0 * kAdx;
                A[i][i+1] = -kAdx;
                b[i] = source_term;
            });
        
        if (num_nodes <= 1) {
            // Single node case - no off-diagonal needed
        } else {
            A[num_nodes-1][num_nodes-2] = -kAdx;
        }
        A[num_nodes-1][num_nodes-1] = 3.0 * kAdx;
        b[num_nodes-1] = source_term + 2.0 * kAdx * T_B;
    }
    
    void displaySystem() {
        std::printf("\n=== Linear System ===\n");
        std::printf("Coefficient Matrix A:\n");
        
        std::vector<int> row_indices(num_nodes);
        std::iota(row_indices.begin(), row_indices.end(), 0);
        
        std::for_each(row_indices.begin(), row_indices.end(), [this](int i) {
            std::vector<int> col_indices(num_nodes);
            std::iota(col_indices.begin(), col_indices.end(), 0);
            
            std::for_each(col_indices.begin(), col_indices.end(), [this, i](int j) {
                std::printf("%8.2f ", A[i][j]);
            });
            std::printf(" | %.6f\n", b[i]);
        });
    }
    
    bool solveGaussJordan() {
        int n = num_nodes;
        std::vector<std::vector<double>> augmented(n, std::vector<double>(n + 1, 0.0));
        
        std::vector<int> row_indices(n);
        std::iota(row_indices.begin(), row_indices.end(), 0);
        
        std::for_each(row_indices.begin(), row_indices.end(), [this, n, &augmented](int i) {
            std::copy(A[i].begin(), A[i].end(), augmented[i].begin());
            augmented[i][n] = b[i];
        });
        
        std::vector<int> pivot_indices(n);
        std::iota(pivot_indices.begin(), pivot_indices.end(), 0);
        
        for (int pivot : pivot_indices) {
            std::vector<int> candidate_rows;
            for (int row = pivot; row < n; ++row) {
                candidate_rows.push_back(row);
            }
            
            auto max_it = std::max_element(candidate_rows.begin(), candidate_rows.end(),
                [&augmented, pivot](int row1, int row2) {
                    return std::fabs(augmented[row1][pivot]) < std::fabs(augmented[row2][pivot]);
                });
            
            int max_row = *max_it;
            
            if (max_row == pivot) {
                // Already in correct position
            } else {
                std::swap(augmented[pivot], augmented[max_row]);
            }
            
            if (std::fabs(augmented[pivot][pivot]) >= 1e-12) {
                double pivot_val = augmented[pivot][pivot];
                
                std::vector<int> col_indices;
                for (int col = pivot; col <= n; ++col) {
                    col_indices.push_back(col);
                }
                
                std::for_each(col_indices.begin(), col_indices.end(),
                    [&augmented, pivot, pivot_val](int col) {
                        augmented[pivot][col] /= pivot_val;
                    });
                
                std::vector<int> elimination_rows;
                for (int row = 0; row < n; ++row) {
                    elimination_rows.push_back(row);
                }
                
                std::for_each(elimination_rows.begin(), elimination_rows.end(),
                    [&augmented, pivot, n](int row) {
                        if (row == pivot) {
                            return;
                        }
                        double factor = augmented[row][pivot];
                        std::vector<int> col_indices;
                        for (int col = pivot; col <= n; ++col) {
                            col_indices.push_back(col);
                        }
                        std::for_each(col_indices.begin(), col_indices.end(),
                            [&augmented, row, pivot, factor](int col) {
                                augmented[row][col] -= factor * augmented[pivot][col];
                            });
                    });
            } else {
                std::fprintf(stderr, "Error: Singular matrix detected!\n");
                return false;
            }
        }
        
        T.resize(n);
        std::transform(augmented.begin(), augmented.end(), T.begin(),
            [n](const std::vector<double>& row) {
                return row[n];
            });
        
        return true;
    }
    
    void displayResults() {
        std::printf("\n=== Temperature Distribution ===\n");
        
        std::vector<int> node_indices(num_nodes);
        std::iota(node_indices.begin(), node_indices.end(), 0);
        
        std::for_each(node_indices.begin(), node_indices.end(), [this](int i) {
            std::printf("T%d = %.2f °C\n", i + 1, T[i]);
        });
    }
    
    void writeResults(const std::string& filename) {
        std::ofstream file(filename);
        if (!file.is_open()) {
            std::fprintf(stderr, "Error: Cannot open output file %s\n", filename.c_str());
            return;
        }
        
        file << "=== CFD Heat Diffusion Solution ===" << std::endl;
        file << "Parameters:" << std::endl;
        file << "Thickness: " << L << " m" << std::endl;
        file << "Thermal conductivity: " << k << " W/m.K" << std::endl;
        file << "Heat generation: " << q << " W/m³" << std::endl;
        file << "Boundary T_A: " << T_A << " °C" << std::endl;
        file << "Boundary T_B: " << T_B << " °C" << std::endl;
        file << "Number of nodes: " << num_nodes << std::endl;
        file << std::endl;
        
        file << "Temperature Distribution:" << std::endl;
        file << std::fixed << std::setprecision(2);
        
        std::vector<int> node_indices(num_nodes);
        std::iota(node_indices.begin(), node_indices.end(), 0);
        
        std::for_each(node_indices.begin(), node_indices.end(), [this, &file](int i) {
            file << "T" << (i + 1) << " = " << T[i] << " °C" << std::endl;
        });
        
        file.close();
        std::printf("\nResults written to %s\n", filename.c_str());
    }
};

} // namespace HeatDiffusion
} // namespace CFD

int main() {
    CFD::HeatDiffusion::HeatDiffusionSolver solver;
    
    if (solver.readParameters("input.txt")) {
        solver.buildSystem();
        
        if (solver.solveGaussJordan()) {
            solver.displayResults();
            solver.writeResults("output.txt");
            
            std::printf("\nSolution completed successfully!\n");
            return 0;
        } else {
            std::fprintf(stderr, "Failed to solve the linear system. Exiting...\n");
            return 1;
        }
    } else {
        std::fprintf(stderr, "Failed to read parameters. Exiting...\n");
        return 1;
    }
}
