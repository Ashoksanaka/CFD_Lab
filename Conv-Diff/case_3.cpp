#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

using namespace std;

vector<double> gaussElimination(vector<vector<double>> &mat) {
    int n = mat.size();

    for (int k = 0; k < n; k++) {
        
        int i_max = k;
        double v_max = fabs(mat[i_max][k]);
        
        for (int i = k + 1; i < n; i++) {
            if (fabs(mat[i][k]) > v_max) {
                v_max = fabs(mat[i][k]);
                i_max = i;
            }
        }

        if (fabs(mat[i_max][k]) < 1e-9) {
            cerr << "Singular Matrix: No unique solution." << endl;
            return vector<double>();
        }

        if (i_max != k) {
            swap(mat[k], mat[i_max]);
        }

        for (int i = k + 1; i < n; i++) {
            double factor = mat[i][k] / mat[k][k];
            
            for (int j = k; j <= n; j++) {
                mat[i][j] -= mat[k][j] * factor;
            }
        }
    }

    vector<double> solution(n);
    
    for (int i = n - 1; i >= 0; i--) {
        solution[i] = mat[i][n];
        
        for (int j = i + 1; j < n; j++) {
            solution[i] -= mat[i][j] * solution[j];
        }
        
        solution[i] /= mat[i][i];
    }

    return solution;
}

double analyticalSolution(double x, double phi_A, double phi_B, double rho, double u, double Gamma, double L) {
    double Pe = rho * u * L / Gamma;
    
    return phi_A + (phi_B - phi_A) * (exp(Pe * x / L) - 1) / (exp(Pe) - 1);
}

void solveConvectionDiffusionCase3(double phi_A, double phi_B, int num_cells, double u) {
    
    double L = 1.0;
    double rho = 1.0;
    double Gamma = 0.1;
    
    double dx = L / num_cells;
    double F = rho * u;
    double D = Gamma / dx;
    double Pe_cell = F / D;
    
    cout << "Problem Parameters (Case 3):" << endl;
    cout << "L = " << L << " m, rho = " << rho << " kg/m³, Gamma = " << Gamma << " kg/m.s" << endl;
    cout << "u = " << u << " m/s, F = " << F << ", D = " << D << endl;
    cout << "dx = " << dx << " m, Number of cells = " << num_cells << endl;
    cout << "Boundary conditions: phi_A = " << phi_A << ", phi_B = " << phi_B << endl;
    cout << "Cell Peclet number (F/D) = " << Pe_cell << endl << endl;
    
    int n = num_cells;
    vector<vector<double>> augmented(n, vector<double>(n + 1, 0.0));
    
    for (int i = 0; i < n; i++) {
        if (i == 0) { 
            double a_E = D - F/2.0;
            double S_u = (2.0 * D + F) * phi_A;
            double a_P = 3.0 * D + F/2.0;
            
            augmented[i][i] = a_P;
            if (n > 1) {
                augmented[i][i + 1] = -a_E;
            }
            augmented[i][n] = S_u;
        }
        else if (i == n - 1) { 
            double a_W = D + F/2.0;
            double S_u = (2.0 * D - F) * phi_B;
            double a_P = 3.0 * D - F/2.0;
            
            augmented[i][i - 1] = -a_W;
            augmented[i][i] = a_P;
            augmented[i][n] = S_u;
        }
        else { 
            double a_W = D + F/2.0;
            double a_E = D - F/2.0;
            double a_P = a_W + a_E;
            
            augmented[i][i - 1] = -a_W;
            augmented[i][i] = a_P;
            augmented[i][i + 1] = -a_E;
            augmented[i][n] = 0.0;
        }
    }
    
    cout << "Matrix Size: " << n << " x " << n + 1 << endl;
    cout << "First few rows of Augmented Matrix:" << endl;
    int display_rows = min(3, n);
    
    for (int i = 0; i < display_rows; i++) {
        cout << "Row " << (i + 1) << ": ";
        for (int j = 0; j <= min(5, n); j++) {
            cout << setw(10) << setprecision(4) << augmented[i][j] << " ";
        }
        if (n > 5) cout << "...";
        cout << endl;
    }
    if (n > 3) cout << "... (showing first 3 rows only)" << endl;
    cout << endl;
    
    vector<double> solution = gaussElimination(augmented);
    
    if (solution.empty()) {
        cerr << "Failed to solve the system." << endl;
        return;
    }
    
    cout << "Numerical Solution (Case 3):" << endl;
    
    for (int i = 0; i < min(10, n); i++) {
        double x = (i + 0.5) * dx;
        double analytical = analyticalSolution(x, phi_A, phi_B, rho, u, Gamma, L);
        cout << "phi_" << (i + 1) << " = " << fixed << setprecision(4) << solution[i] 
             << " (Analytical: " << analytical << ")" << endl;
    }
    
    if (n > 10) {
        cout << "... (showing first 10 values only)" << endl;
        cout << "Last few values:" << endl;
        for (int i = max(0, n - 5); i < n; i++) {
            double x = (i + 0.5) * dx;
            double analytical = analyticalSolution(x, phi_A, phi_B, rho, u, Gamma, L);
            cout << "phi_" << (i + 1) << " = " << fixed << setprecision(4) << solution[i] 
                 << " (Analytical: " << analytical << ")" << endl;
        }
    }
    
    ofstream outFile("output_case3.txt");
    if (outFile.is_open()) {
        outFile << "Convection-Diffusion Problem Solution (Case 3)" << endl;
        outFile << "==============================================" << endl;
        outFile << "Parameters: u = " << u << " m/s, " << num_cells << " cells" << endl;
        outFile << "F = " << F << ", D = " << D << ", F/D ratio = " << Pe_cell << endl;
        outFile << "Grid spacing: dx = " << dx << " m" << endl << endl;
        
        outFile << "Results (Computed using Central Differencing):" << endl;
        outFile << setw(8) << "Node" << setw(10) << "x" << setw(12) << "Numerical" << setw(12) << "Analytical" << setw(12) << "Error" << endl;
        outFile << string(54, '-') << endl;
        
        double max_error = 0.0;
        double rms_error = 0.0;
        
        for (int i = 0; i < n; i++) {
            double x = (i + 0.5) * dx;
            double analytical = analyticalSolution(x, phi_A, phi_B, rho, u, Gamma, L);
            double error = fabs(solution[i] - analytical);
            
            max_error = max(max_error, error);
            rms_error += error * error;
            
            outFile << setw(8) << (i + 1) << setw(10) << fixed << setprecision(3) << x 
                    << setw(12) << setprecision(6) << solution[i] 
                    << setw(12) << analytical 
                    << setw(12) << error << endl;
        }
        
        rms_error = sqrt(rms_error / n);
        
        outFile << endl << "Error Analysis:" << endl;
        outFile << "Maximum Error: " << max_error << endl;
        outFile << "RMS Error: " << rms_error << endl;
        
        outFile.close();
        
        cout << "\nDetailed results saved to output_case3.txt" << endl;
        cout << "Maximum Error: " << max_error << endl;
        cout << "RMS Error: " << rms_error << endl;
    }
}

int main() {
    
    double phi_A, phi_B, u;
    int num_cells;
    
    ifstream inFile("input_case3.txt");
    
    if (inFile.is_open()) {
        string line;
        
        while (getline(inFile, line)) {
            stringstream ss(line);
            string key;
            
            ss >> key;
            
            if (key == "phi_0") {
                string equals;
                ss >> equals >> phi_A;
            }
            else if (key == "phi_L") {
                string equals;
                ss >> equals >> phi_B;
            }
            else if (key == "number_of_cells") {
                string equals;
                ss >> equals >> num_cells;
            }
            else if (key == "u") {
                string equals;
                ss >> equals >> u;
            }
        }
        inFile.close();
        
        cout << "Successfully read input parameters from input_case3.txt" << endl;
    }
    else {
        cout << "Input file not found. Using values for Case 3." << endl;
        
        phi_A = 1.0;
        phi_B = 0.0;
        num_cells = 20;
        u = 2.5;
        
        ofstream createFile("input_case3.txt");
        if (createFile.is_open()) {
            createFile << "phi_0 = 1.0" << endl;
            createFile << "phi_L = 0.0" << endl;
            createFile << "number_of_cells = 20" << endl;
            createFile << "u = 2.5" << endl;
            createFile.close();
            cout << "Created input_case3.txt with Case 3 values." << endl;
        }
    }
    
    solveConvectionDiffusionCase3(phi_A, phi_B, num_cells, u);
    
    return 0;
}
