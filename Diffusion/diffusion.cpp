#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <cmath>
#include <iomanip>

using namespace std;

class HeatDiffusionSolver {
private:
    double L;
    double k;
    double q;
    double T_A, T_B;
    
    int num_nodes;
    double dx;
    
    vector<vector<double>> A;
    vector<double> b;
    vector<double> T;
    
public:
    bool readParameters(const string& filename) {
        ifstream file(filename);
        if (!file.is_open()) {
            cerr << "Error: Cannot open input file " << filename << endl;
            return false;
        }
        
        string line;
        while (getline(file, line)) {
            stringstream ss(line);
            string key;
            ss >> key;
            
            if (key == "Thickness") {
                string equals;
                ss >> equals >> L;
                L /= 100.0;
            }
            else if (key == "thermal_conductivity") {
                string equals;
                ss >> equals >> k;
            }
            else if (key == "Uniform_Heat_Generation") {
                string equals;
                ss >> equals >> q;
                q *= 1000.0;
            }
            else if (key == "Temperature_A") {
                string equals;
                ss >> equals >> T_A;
            }
            else if (key == "Temperature_B") {
                string equals;
                ss >> equals >> T_B;
            }
            else if (key == "Number_of_nodes") {
                string equals;
                ss >> equals >> num_nodes;
            }
        }
        
        file.close();
        
        if (num_nodes < 2) {
            cerr << "Error: Number of nodes must be at least 2" << endl;
            return false;
        }
        
        dx = L / num_nodes;
        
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
    
    void buildSystem() {
        A.resize(num_nodes, vector<double>(num_nodes, 0.0));
        b.resize(num_nodes, 0.0);
        
        double area = 1.0;
        double kAdx = k * area / dx;
        double source_term = q * area * dx;
        
        A[0][0] = 3.0 * kAdx;
        if (num_nodes > 1) {
            A[0][1] = -kAdx;
        }
        b[0] = source_term + 2.0 * kAdx * T_A;
        
        for (int i = 1; i < num_nodes - 1; i++) {
            A[i][i-1] = -kAdx;
            A[i][i] = 2.0 * kAdx;
            A[i][i+1] = -kAdx;
            b[i] = source_term;
        }
        
        if (num_nodes > 1) {
            A[num_nodes-1][num_nodes-2] = -kAdx;
        }
        A[num_nodes-1][num_nodes-1] = 3.0 * kAdx;
        b[num_nodes-1] = source_term + 2.0 * kAdx * T_B;
    }
    
    void displaySystem() {
        cout << "\n=== Linear System ===" << endl;
        cout << "Coefficient Matrix A:" << endl;
        for (int i = 0; i < num_nodes; i++) {
            for (int j = 0; j < num_nodes; j++) {
                cout << setw(8) << A[i][j] << " ";
            }
            cout << " | " << b[i] << endl;
        }
    }
    
    bool solveGaussJordan() {
        int n = num_nodes;
        vector<vector<double>> augmented(n, vector<double>(n + 1, 0.0));
        
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                augmented[i][j] = A[i][j];
            }
            augmented[i][n] = b[i];
        }
        
        for (int pivot = 0; pivot < n; pivot++) {
            int max_row = pivot;
            double max_val = fabs(augmented[pivot][pivot]);
            
            for (int row = pivot + 1; row < n; row++) {
                if (fabs(augmented[row][pivot]) > max_val) {
                    max_val = fabs(augmented[row][pivot]);
                    max_row = row;
                }
            }
            
            if (max_row != pivot) {
                swap(augmented[pivot], augmented[max_row]);
            }
            
            if (fabs(augmented[pivot][pivot]) < 1e-12) {
                cerr << "Error: Singular matrix detected!" << endl;
                return false;
            }
            
            double pivot_val = augmented[pivot][pivot];
            for (int col = pivot; col <= n; col++) {
                augmented[pivot][col] /= pivot_val;
            }
            
            for (int row = 0; row < n; row++) {
                if (row != pivot) {
                    double factor = augmented[row][pivot];
                    for (int col = pivot; col <= n; col++) {
                        augmented[row][col] -= factor * augmented[pivot][col];
                    }
                }
            }
        }
        
        T.resize(n);
        for (int i = 0; i < n; i++) {
            T[i] = augmented[i][n];
        }
        
        return true;
    }
    
    void displayResults() {
        cout << "\n=== Temperature Distribution ===" << endl;
        cout << fixed << setprecision(2);
        
        for (int i = 0; i < num_nodes; i++) {
            cout << "T" << (i + 1) << " = " << T[i] << " °C" << endl;
        }
    }
    
    void writeResults(const string& filename) {
        ofstream file(filename);
        if (!file.is_open()) {
            cerr << "Error: Cannot open output file " << filename << endl;
            return;
        }
        
        file << "=== CFD Heat Diffusion Solution ===" << endl;
        file << "Parameters:" << endl;
        file << "Thickness: " << L << " m" << endl;
        file << "Thermal conductivity: " << k << " W/m.K" << endl;
        file << "Heat generation: " << q << " W/m³" << endl;
        file << "Boundary T_A: " << T_A << " °C" << endl;
        file << "Boundary T_B: " << T_B << " °C" << endl;
        file << "Number of nodes: " << num_nodes << endl;
        file << endl;
        
        file << "Temperature Distribution:" << endl;
        file << fixed << setprecision(2);
        for (int i = 0; i < num_nodes; i++) {
            file << "T" << (i + 1) << " = " << T[i] << " °C" << endl;
        }
        
        file.close();
        cout << "\nResults written to " << filename << endl;
    }
};

int main() {
    HeatDiffusionSolver solver;
    
    if (!solver.readParameters("input.txt")) {
        cerr << "Failed to read parameters. Exiting..." << endl;
        return 1;
    }
    
    solver.buildSystem();
    
    if (!solver.solveGaussJordan()) {
        cerr << "Failed to solve the linear system. Exiting..." << endl;
        return 1;
    }
    
    solver.displayResults();
    solver.writeResults("output.txt");
    
    cout << "\nSolution completed successfully!" << endl;
    return 0;
}
