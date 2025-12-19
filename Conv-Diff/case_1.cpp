#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <memory>
#include <map>
#include <functional>
#include <utility>

using namespace std;

namespace CFD {
    class ConvectionDiffusionSolver {
    private:
        struct MatrixRow {
            vector<double> data;
            MatrixRow(size_t size) : data(size, 0.0) {}
            double& operator[](size_t idx) { return data[idx]; }
            const double& operator[](size_t idx) const { return data[idx]; }
        };
        
        using Matrix = vector<MatrixRow>;
        
        static constexpr double EPSILON = 1e-9;
        static constexpr double LENGTH = 1.0;
        static constexpr double DENSITY = 1.0;
        static constexpr double GAMMA = 0.1;
        
        enum class CellType {
            FIRST,
            LAST,
            INTERIOR
        };
        
        struct CellCoefficients {
            double diag;
            double lower;
            double upper;
            double rhs;
        };
        
        static CellType classifyCell(int index, int totalCells) {
            if (index == 0) return CellType::FIRST;
            if (index == totalCells - 1) return CellType::LAST;
            return CellType::INTERIOR;
        }
        
        static CellCoefficients computeCoefficients(CellType type, double D, double F, 
                                                     double phi_A, double phi_B) {
            static const map<CellType, function<CellCoefficients(double, double, double, double)>> coeffMap = {
                {CellType::FIRST, [](double D, double F, double phi_A, double) {
                    return CellCoefficients{
                        3.0 * D + F / 2.0,
                        0.0,
                        -(D - F / 2.0),
                        (2.0 * D + F) * phi_A
                    };
                }},
                {CellType::LAST, [](double D, double F, double, double phi_B) {
                    return CellCoefficients{
                        3.0 * D - F / 2.0,
                        -(D + F / 2.0),
                        0.0,
                        (2.0 * D - F) * phi_B
                    };
                }},
                {CellType::INTERIOR, [](double D, double F, double, double) {
                    return CellCoefficients{
                        2.0 * D,
                        -(D + F / 2.0),
                        -(D - F / 2.0),
                        0.0
                    };
                }}
            };
            
            return coeffMap.at(type)(D, F, phi_A, phi_B);
        }
        
        static unique_ptr<Matrix> createAugmentedMatrix(int numCells, double D, double F,
                                                         double phi_A, double phi_B) {
            auto matrix = make_unique<Matrix>();
            matrix->reserve(numCells);
            
            for (int i = 0; i < numCells; ++i) {
                matrix->emplace_back(numCells + 1);
                CellType cellType = classifyCell(i, numCells);
                CellCoefficients coeffs = computeCoefficients(cellType, D, F, phi_A, phi_B);
                
                (*matrix)[i][i] = coeffs.diag;
                if (coeffs.lower != 0.0 && i > 0) {
                    (*matrix)[i][i - 1] = coeffs.lower;
                }
                if (coeffs.upper != 0.0 && i < numCells - 1) {
                    (*matrix)[i][i + 1] = coeffs.upper;
                }
                (*matrix)[i][numCells] = coeffs.rhs;
            }
            
            return matrix;
        }
        
        static vector<double> gaussElimination(unique_ptr<Matrix> matrix) {
            if (!matrix) {
                return vector<double>();
            }
            
            size_t n = matrix->size();
            
            for (size_t k = 0; k < n; ++k) {
                auto rowBegin = matrix->begin() + k;
                auto rowEnd = matrix->end();
                
                auto maxRowIt = max_element(rowBegin, rowEnd, 
                    [k](const MatrixRow& a, const MatrixRow& b) {
                        return fabs(a[k]) < fabs(b[k]);
                    });
                
                size_t i_max = distance(matrix->begin(), maxRowIt);
                
                if (fabs((*matrix)[i_max][k]) < EPSILON) {
                    cerr << "Singular Matrix: No unique solution." << endl;
                    return vector<double>();
                }
                
                if (i_max != k) {
                    swap((*matrix)[k], (*matrix)[i_max]);
                }
                
                for_each(matrix->begin() + k + 1, matrix->end(),
                        [k, &matrix](MatrixRow& row) {
                            double factor = row[k] / (*matrix)[k][k];
                            transform((*matrix)[k].data.begin() + k, 
                                     (*matrix)[k].data.end(),
                                     row.data.begin() + k,
                                     row.data.begin() + k,
                                     [factor](double pivot, double current) {
                                         return current - pivot * factor;
                                     });
                        });
            }
            
            vector<double> solution(n);
            
            for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
                solution[i] = (*matrix)[i][n];
                
                double sum = 0.0;
                for (size_t j = i + 1; j < n; ++j) {
                    sum += (*matrix)[i][j] * solution[j];
                }
                
                solution[i] = (solution[i] - sum) / (*matrix)[i][i];
            }
            
            return solution;
        }
        
        void printParameters(double u, int numCells, double dx, double F, 
                            double D, double phi_A, double phi_B) const {
            cout << "Problem Parameters:" << endl;
            cout << "L = " << LENGTH << " m, rho = " << DENSITY 
                 << " kg/m³, Gamma = " << GAMMA << " kg/m.s" << endl;
            cout << "u = " << u << " m/s, F = " << F << ", D = " << D << endl;
            cout << "dx = " << dx << " m, Number of cells = " << numCells << endl;
            cout << "Boundary conditions: phi_A = " << phi_A 
                 << ", phi_B = " << phi_B << endl << endl;
        }
        
        void printSolution(const vector<double>& solution) const {
            cout << "Solution:" << endl;
            for_each(solution.begin(), solution.end(), 
                    [index = 1](double value) mutable {
                        cout << "phi_" << index++ << " = " << fixed 
                             << setprecision(4) << value << endl;
                    });
        }
        
        void writeResults(const vector<double>& solution, double u, int numCells) const {
            ofstream outFile("output_case1.txt");
            if (!outFile.is_open()) {
                return;
            }
            
            outFile << "Convection-Diffusion Problem Solution (Case 1)" << endl;
            outFile << "==============================================" << endl;
            outFile << "Parameters: u = " << u << " m/s, " << numCells << " cells" << endl << endl;
            
            outFile << "Results:" << endl;
            for_each(solution.begin(), solution.end(),
                    [index = 1, &outFile](double value) mutable {
                        outFile << "phi_" << index++ << " = " << fixed 
                                << setprecision(4) << value << endl;
                    });
            
            outFile.close();
            cout << "\nResults saved to output_case1.txt" << endl;
        }
        
    public:
        void solve(double phi_A, double phi_B, int numCells, double u) const {
            double dx = LENGTH / numCells;
            double F = DENSITY * u;
            double D = GAMMA / dx;
            
            printParameters(u, numCells, dx, F, D, phi_A, phi_B);
            
            auto augmentedMatrix = createAugmentedMatrix(numCells, D, F, phi_A, phi_B);
            vector<double> solution = gaussElimination(move(augmentedMatrix));
            
            if (solution.empty()) {
                return;
            }
            
            printSolution(solution);
            writeResults(solution, u, numCells);
        }
    };
    
    class InputParser {
    private:
        struct InputParams {
            double phi_A = 1.0;
            double phi_B = 0.0;
            int numCells = 5;
            double u = 0.1;
        };
        
        using ParameterSetter = function<void(InputParams&, double)>;
        static const map<string, ParameterSetter> paramSetters;
        
        static void setPhiA(InputParams& params, double value) { params.phi_A = value; }
        static void setPhiB(InputParams& params, double value) { params.phi_B = value; }
        static void setNumCells(InputParams& params, double value) { params.numCells = static_cast<int>(value); }
        static void setU(InputParams& params, double value) { params.u = value; }
        
    public:
        static pair<InputParams, bool> parseInput(const string& filename) {
            InputParams params;
            ifstream inFile(filename);
            
            if (!inFile.is_open()) {
                return make_pair(params, false);
            }
            
            cout << "Reading input parameters from " << filename << "..." << endl;
            
            string line;
            while (getline(inFile, line)) {
                stringstream ss(line);
                string key, equals;
                double value;
                
                if (!(ss >> key >> equals >> value)) {
                    continue;
                }
                
                auto it = paramSetters.find(key);
                if (it != paramSetters.end()) {
                    it->second(params, value);
                }
            }
            
            inFile.close();
            cout << "Successfully read input parameters from " << filename << endl;
            return make_pair(params, true);
        }
        
        static void createDefaultInput(const string& filename) {
            ofstream createFile(filename);
            if (!createFile.is_open()) {
                cout << "Warning: Could not create " << filename << " file." << endl;
                return;
            }
            
            createFile << "phi_0 = 1.0" << endl;
            createFile << "phi_L = 0.0" << endl;
            createFile << "number_of_cells = 5" << endl;
            createFile << "u = 0.1" << endl;
            createFile.close();
            cout << "Created " << filename << " with default values." << endl;
        }
    };
    
    const map<string, InputParser::ParameterSetter> InputParser::paramSetters = {
        {"phi_0", InputParser::setPhiA},
        {"phi_L", InputParser::setPhiB},
        {"number_of_cells", InputParser::setNumCells},
        {"u", InputParser::setU}
    };
}

int main() {
    const string inputFile = "input_case1.txt";
    
    pair<CFD::InputParser::InputParams, bool> parseResult = 
        CFD::InputParser::parseInput(inputFile);
    
    if (!parseResult.second) {
        cout << "Input file not found. Using default values for Case 1." << endl;
        CFD::InputParser::createDefaultInput(inputFile);
    }
    
    CFD::ConvectionDiffusionSolver solver;
    solver.solve(parseResult.first.phi_A, parseResult.first.phi_B, 
                 parseResult.first.numCells, parseResult.first.u);
    
    return 0;
}
