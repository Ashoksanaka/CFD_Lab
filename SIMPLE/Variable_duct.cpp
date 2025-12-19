#include <iostream>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <map>
#include <functional>
#include <numeric>

namespace SimpleAlgorithm {
    constexpr int MAXN = 200;   // maximum number of velocity faces

    class VariableDuctSolver {
    private:
        int N;
        float d, u_in, p_out, tol;
        int maxIter;
        float area_base, area_coefficient;

        std::vector<float> u;         // u[1..N]
        std::vector<float> p;         // p[0..N-1]
        std::vector<float> pc;        // p'
        std::vector<float> A;         // area at velocity nodes

        std::vector<float> a, b, c, rhs;
        std::vector<float> pprime;

        using ParameterSetter = std::function<void(float)>;
        std::map<std::string, ParameterSetter> parameterMap;

        void initializeParameterMap() {
            parameterMap["number_of_velocity_faces"] = [this](float val) { N = static_cast<int>(val); };
            parameterMap["d"] = [this](float val) { d = val; };
            parameterMap["u_in"] = [this](float val) { u_in = val; };
            parameterMap["p_out"] = [this](float val) { p_out = val; };
            parameterMap["tolerance"] = [this](float val) { tol = val; };
            parameterMap["max_iterations"] = [this](float val) { maxIter = static_cast<int>(val); };
            parameterMap["area_base"] = [this](float val) { area_base = val; };
            parameterMap["area_coefficient"] = [this](float val) { area_coefficient = val; };
        }

        bool readParameters(const std::string& filename) {
            std::ifstream infile(filename);
            if (!infile.is_open()) {
                std::cerr << "Error: Cannot open input file '" << filename << "'\n";
                return false;
            }

            std::string line;
            while (std::getline(infile, line)) {
                if (!line.empty() && line[0] != '#') {
                    std::istringstream iss(line);
                    std::string key, equals;
                    float val;
                    
                    if (iss >> key >> equals >> val && equals == "=") {
                        auto it = parameterMap.find(key);
                        if (it != parameterMap.end()) {
                            it->second(val);
                        }
                    }
                }
            }
            infile.close();
            return true;
        }

        bool validateParameters() const {
            if (N >= 3 && N <= MAXN) {
                return true;
            }
            std::cerr << "Error: N must be between 3 and " << MAXN << ".\n";
            return false;
        }

        void initializeArea() {
            int index = 1;
            std::generate_n(std::begin(A) + 1, N,
                           [this, &index]() mutable {
                               return area_base + area_coefficient * (index++ - 1);
                           });
        }

        void initializeVelocities() {
            int index = 1;
            std::generate_n(std::begin(u) + 1, N,
                           [&index]() mutable {
                               return (index++ % 2 == 0) ? 8.0f : 11.0f;
                           });
            u[1] = u_in;
        }

        void initializePressures() {
            std::fill(std::begin(p), std::end(p), 0.0f);
            p[N-1] = p_out;
        }

        void buildTridiagonalSystem(int K) {
            std::for_each(std::begin(a), std::begin(a) + K,
                         [this, K](float& elem) {
                             int i = static_cast<int>(&elem - &a[0]);
                             
                             switch (i) {
                                 case 0:
                                     a[i] = 0.0f;
                                     b[i] = A[2] + A[1];
                                     c[i] = -A[2];
                                     break;
                                 default:
                                     if (i == K-1) {
                                         a[i] = -A[i+1];
                                         b[i] = A[i+1] + A[i+2];
                                         c[i] = 0.0f;
                                     } else {
                                         a[i] = -A[i+1];
                                         b[i] = A[i+1] + A[i+2];
                                         c[i] = -A[i+2];
                                     }
                                     break;
                             }
                         });
        }

        void computeRHS(int K) {
            int idx = 0;
            std::for_each(std::begin(rhs), std::begin(rhs) + K,
                         [this, &idx](float& r) {
                             float term = A[idx+2] * u[idx+2] - A[idx+1] * u[idx+1];
                             r = -term / d;
                             idx++;
                         });
        }

        void thomasAlgorithmForward(int K) {
            int idx = 1;
            std::for_each(std::begin(a) + 1, std::begin(a) + K,
                         [this, &idx](float& elem) {
                             float m = a[idx] / b[idx-1];
                             b[idx] -= m * c[idx-1];
                             rhs[idx] -= m * rhs[idx-1];
                             idx++;
                         });
        }

        void thomasAlgorithmBackward(int K) {
            pprime[K-1] = rhs[K-1] / b[K-1];
            
            for (int i = K-2; i >= 0; --i) {
                pprime[i] = (rhs[i] - c[i] * pprime[i+1]) / b[i];
            }
        }

        float correctVelocities() {
            float max_diff = 0.0f;
            int idx = 2;
            std::for_each(std::begin(u) + 2, std::begin(u) + N + 1,
                         [this, &max_diff, &idx](float& vel) {
                             float u_old = vel;
                             float up = d * (pc[idx-2] - pc[idx-1]);
                             vel = u_old + up;
                             float change = std::abs(vel - u_old);
                             if (change > max_diff) max_diff = change;
                             idx++;
                         });
            
            u[1] = u_in;
            return max_diff;
        }

        void updatePressures() {
            std::transform(std::begin(p), std::begin(p) + N - 1,
                          std::begin(pc),
                          std::begin(p),
                          [](float p_val, float pc_val) {
                              return p_val + pc_val;
                          });
            p[N-1] = p_out;
        }

    public:
        VariableDuctSolver() : N(0), d(0.0f), u_in(0.0f), p_out(0.0f), 
                               tol(0.0f), maxIter(0), area_base(0.0f), 
                               area_coefficient(0.0f) {
            initializeParameterMap();
        }

        bool solve(const std::string& inputFile, const std::string& outputFile) {
            if (!readParameters(inputFile)) {
                return false;
            }

            if (!validateParameters()) {
                return false;
            }

            // Resize vectors
            u.resize(N + 1);
            p.resize(N);
            pc.resize(N);
            A.resize(N + 1);
            
            int K = N - 1;
            a.resize(K);
            b.resize(K);
            c.resize(K);
            rhs.resize(K);
            pprime.resize(K);

            initializeArea();
            initializeVelocities();
            initializePressures();

            std::ofstream outfile(outputFile);
            if (!outfile.is_open()) {
                std::cerr << "Error: Cannot open output file '" << outputFile << "'\n";
                return false;
            }

            float diff = 1.0f;
            int iter = 0;

            outfile << "Starting SIMPLE iterations...\n\n";

            while (diff > tol && iter < maxIter) {
                iter++;

                buildTridiagonalSystem(K);
                computeRHS(K);
                thomasAlgorithmForward(K);
                thomasAlgorithmBackward(K);

                // Fill p'
                std::copy(std::begin(pprime), std::end(pprime), std::begin(pc));
                pc[N-1] = 0.0f;

                diff = correctVelocities();
                updatePressures();

                outfile << "Iter " << std::setw(4) << iter << ": max Δu = " 
                        << std::scientific << std::setprecision(6) << diff << "\n";
            }

            outfile << "\nConverged in " << iter << " iterations.\n";

            outfile << "\nFinal velocities:\n";
            outfile << std::fixed << std::setprecision(6);
            int vel_idx = 1;
            std::for_each(std::begin(u) + 1, std::begin(u) + N + 1,
                         [&outfile, &vel_idx](const float& vel) {
                             outfile << "u[" << vel_idx << "] = " << vel << "\n";
                             vel_idx++;
                         });

            outfile << "\nFinal pressures:\n";
            int press_idx = 0;
            std::for_each(std::begin(p), std::end(p),
                         [&outfile, &press_idx](const float& press) {
                             outfile << "p[" << press_idx << "] = " << press << "\n";
                             press_idx++;
                         });

            outfile.close();
            return true;
        }
    };
}

int main() {
    SimpleAlgorithm::VariableDuctSolver solver;
    
    if (!solver.solve("input_variable.txt", "output_variable.txt")) {
        return 1;
    }
    
    return 0;
}
