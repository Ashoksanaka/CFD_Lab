#include <iostream>
#include <fstream>
#include <algorithm>
#include <map>
#include <vector>
using namespace std;

// Loads numbers from a file where the first value is n followed by n integers
// Returns true on success and fills `numbers`.
bool load_numbers(const string &filename, vector<int> &numbers) {
    ifstream inFile(filename);
    if (!inFile.is_open()) {
        cout << "Error: Could not open " << filename << endl;
        return false;
    }

    int n;
    if (!(inFile >> n) || n <= 0) {
        cout << "Error: Invalid or missing count (n) in file" << endl;
        return false;
    }

    numbers.resize(n);
    for (int i = 0; i < n; i++) {
        if (!(inFile >> numbers[i])) {
            cout << "Error: Could not read element " << i + 1 << " of " << n << endl;
            return false;
        }
    }

    return true;
}

// Computes the mean of the values
double compute_mean(const vector<int> &numbers) {
    if (numbers.empty()) return 0.0;
    long long sum = 0;
    for (int x : numbers) sum += x;
    return static_cast<double>(sum) / numbers.size();
}

// Computes the median, sorting a local copy to avoid mutating the caller's data
double compute_median(vector<int> numbers) {
    if (numbers.empty()) return 0.0;
    sort(numbers.begin(), numbers.end());
    size_t n = numbers.size();
    if (n % 2 == 0) {
        return (numbers[n / 2 - 1] + numbers[n / 2]) / 2.0;
    } else {
        return numbers[n / 2];
    }
}

// Computes the modes and returns them. Also sets maxFrequency to the highest count.
vector<int> compute_modes(const vector<int> &numbers, int &maxFrequency) {
    vector<int> modes;
    maxFrequency = 0;
    if (numbers.empty()) return modes;

    map<int, int> frequencyMap; // using map to keep modes sorted ascending
    for (int x : numbers) frequencyMap[x]++;

    for (const auto &p : frequencyMap) {
        if (p.second > maxFrequency) {
            maxFrequency = p.second;
            modes.clear();
            modes.push_back(p.first);
        } else if (p.second == maxFrequency) {
            modes.push_back(p.first);
        }
    }

    return modes;
}

// Prints the results in the required format
void print_results(size_t n, double mean, double median, const vector<int> &modes, int maxFrequency) {
    cout << "Statistical Analysis Results:" << endl;
    cout << "============================" << endl;
    cout << "Number of elements: " << n << endl;
    cout << "Mean: " << mean << endl;
    cout << "Median: " << median << endl;

    cout << "Mode(s): ";
    if (modes.empty()) {
        cout << "None" << endl;
    } else if (modes.size() == 1) {
        cout << modes[0] << " (appears " << maxFrequency << " times)" << endl;
    } else {
        cout << "Multiple modes found: ";
        for (size_t i = 0; i < modes.size(); i++) {
            cout << modes[i];
            if (i < modes.size() - 1) cout << ", ";
        }
        cout << " (each appears " << maxFrequency << " times)" << endl;
    }
}

int main() {
    vector<int> numbers;
    if (!load_numbers("program3.txt", numbers)) {
        return 1;
    }

    double mean = compute_mean(numbers);
    double median = compute_median(numbers);
    int maxFrequency = 0;
    vector<int> modes = compute_modes(numbers, maxFrequency);

    print_results(numbers.size(), mean, median, modes, maxFrequency);
    return 0;
}
