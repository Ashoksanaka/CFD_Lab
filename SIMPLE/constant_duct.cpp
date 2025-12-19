#include <iostream>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <functional>
#include <map>

namespace {
    constexpr int MAXN = 200;   /* maximum number of velocity faces */
}

class SimpleSolver {
private:
    int N;
    float d, u_in, p_out, tol;
    int maxIter;
    
    std::vector<float> u;      /* u[1..N] */
    std::vector<float> p;      /* p[0..N-1] */
    std::vector<float> pc;     /* p' */
    std::vector<float> a, b, c, rhs; /* tridiagonal system */
    std::vector<float> pprime; /* solution of p' */
    
    struct TridiagonalCoeffs {
        float a_val, b_val, c_val;
    };
    
    TridiagonalCoeffs getTridiagonalCoeffs(int i, int K) const {
        switch (i) {
            case 0:
                return {0.0f, 1.0f, -1.0f};
            default:
                if (i == K - 1) {
                    return {-1.0f, 2.0f, 0.0f};
                } else {
                    return {-1.0f, 2.0f, -1.0f};
                }
        }
    }
    
    bool parseParameter(const std::string& key, float val) {
        static std::map<std::string, std::function<void(float)>> paramMap = {
            {"number_of_velocity_faces", [this](float v) { N = static_cast<int>(v); }},
            {"d", [this](float v) { d = v; }},
            {"u_in", [this](float v) { u_in = v; }},
            {"p_out", [this](float v) { p_out = v; }},
            {"tolerance", [this](float v) { tol = v; }},
            {"max_iterations", [this](float v) { maxIter = static_cast<int>(v); }}
        };
        
        auto it = paramMap.find(key);
        if (it != paramMap.end()) {
            it->second(val);
            return true;
        }
        return false;
    }
    
    bool readInputFile(const std::string& filename) {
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
                    parseParameter(key, val);
                }
            }
        }
        infile.close();
        return true;
    }
    
    bool validateInput() const {
        if (N >= 3 && N <= MAXN) {
            return true;
        }
        std::cerr << "Error: N must be between 3 and " << MAXN << ".\n";
        return false;
    }
    
    void initializeVelocities() {
        int index = 1;
        std::generate_n(u.begin() + 1, N, [&index]() {
            float result = (index % 2 == 0) ? 8.0f : 11.0f;
            ++index;
            return result;
        });
        u[1] = u_in;
    }
    
    void initializePressures() {
        std::fill_n(p.begin(), N, 0.0f);
        p[N - 1] = p_out;
    }
    
    void buildTridiagonalSystem(int K) {
        for (int i = 0; i < K; ++i) {
            TridiagonalCoeffs coeffs = getTridiagonalCoeffs(i, K);
            a[i] = coeffs.a_val;
            b[i] = coeffs.b_val;
            c[i] = coeffs.c_val;
        }
    }
    
    void computeRHS(int K) {
        int idx = 0;
        std::generate_n(rhs.begin(), K, [this, &idx]() {
            float result = -(u[idx + 2] - u[idx + 1]) / d;
            ++idx;
            return result;
        });
    }
    
    void thomasForwardElimination(int K) {
        for (int i = 1; i < K; ++i) {
            float m = a[i] / b[i - 1];
            b[i] -= m * c[i - 1];
            rhs[i] -= m * rhs[i - 1];
        }
    }
    
    void thomasBackSubstitution(int K) {
        pprime[K - 1] = rhs[K - 1] / b[K - 1];
        for (int i = K - 2; i >= 0; --i) {
            pprime[i] = (rhs[i] - c[i] * pprime[i + 1]) / b[i];
        }
    }
    
    void buildPressureCorrection(int K) {
        std::copy(pprime.begin(), pprime.begin() + K, pc.begin());
        pc[N - 1] = 0.0f;
    }
    
    float correctVelocities(int K) {
        std::vector<float> changes;
        changes.reserve(N - 1);
        
        for (int i = 2; i <= N; ++i) {
            float u_old = u[i];
            float up = d * (pc[i - 2] - pc[i - 1]);
            u[i] = u_old + up;
            changes.push_back(std::abs(u[i] - u_old));
        }
        
        u[1] = u_in; /* reapply BC */
        
        return *std::max_element(changes.begin(), changes.end());
    }
    
    void updatePressures() {
        std::transform(p.begin(), p.begin() + (N - 1), pc.begin(), p.begin(),
            [](float p_elem, float pc_elem) { return p_elem + pc_elem; });
        p[N - 1] = p_out;
    }
    
    void writeResults(std::ofstream& outfile, int iter) const {
        outfile << "\nConverged in " << iter << " iterations.\n\n";
        
        outfile << "Final velocities:\n";
        outfile << std::fixed << std::setprecision(6);
        int vel_idx = 1;
        std::for_each(u.begin() + 1, u.begin() + N + 1,
            [&outfile, &vel_idx](const float& elem) {
                outfile << "u[" << vel_idx << "] = " << elem << "\n";
                ++vel_idx;
            });
        
        outfile << "\nFinal pressures:\n";
        int press_idx = 0;
        std::for_each(p.begin(), p.begin() + N,
            [&outfile, &press_idx](const float& elem) {
                outfile << "p[" << press_idx << "] = " << elem << "\n";
                ++press_idx;
            });
    }

public:
    SimpleSolver() : N(0), d(0.0f), u_in(0.0f), p_out(0.0f), tol(0.0f), maxIter(0) {}
    
    bool initialize(const std::string& inputFile) {
        if (!readInputFile(inputFile)) {
            return false;
        }
        if (!validateInput()) {
            return false;
        }
        
        u.resize(MAXN + 1);
        p.resize(MAXN);
        pc.resize(MAXN);
        a.resize(MAXN);
        b.resize(MAXN);
        c.resize(MAXN);
        rhs.resize(MAXN);
        pprime.resize(MAXN);
        
        initializeVelocities();
        initializePressures();
        
        return true;
    }
    
    int solve(const std::string& outputFile) {
        std::ofstream outfile(outputFile);
        if (!outfile.is_open()) {
            std::cerr << "Error: Cannot open output file '" << outputFile << "'\n";
            return 1;
        }
        
        float diff = 1.0f;
        int iter = 0;
        int K = N - 1;
        
        outfile << "Starting SIMPLE iterations...\n\n";
        
        while (diff > tol && iter < maxIter) {
            ++iter;
            
            buildTridiagonalSystem(K);
            computeRHS(K);
            thomasForwardElimination(K);
            thomasBackSubstitution(K);
            buildPressureCorrection(K);
            diff = correctVelocities(K);
            updatePressures();
            
            outfile << "Iter " << std::setw(4) << iter << ": max Δu = " 
                    << std::scientific << std::setprecision(6) << diff << "\n";
        }
        
        writeResults(outfile, iter);
        outfile.close();
        
        return 0;
    }
};

int main() {
    SimpleSolver solver;
    
    if (!solver.initialize("input_constant.txt")) {
        return 1;
    }
    
    return solver.solve("output_constant.txt");
}
