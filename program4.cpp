#include <iostream>
#include <fstream>
#include <string>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::ordered_json;

struct Student {
    string name;
    string rollNumber;
    string email;
    float grade;
    long long mobileNumber;
    string department;
    string homeState;
};

void saveStudentData(const Student& student, const string& filename) {
    json studentJson;
    studentJson["Name"] = student.name;
    studentJson["RollNumber"] = student.rollNumber;
    studentJson["EmailID"] = student.email;
    studentJson["Grade"] = student.grade;
    studentJson["MobileNumber"] = student.mobileNumber;
    studentJson["Department"] = student.department;
    studentJson["HomeState"] = student.homeState;

    // Read existing data
    json existingData;
    ifstream inFile(filename);
    if (inFile.is_open()) {
        try {
            inFile >> existingData;
        } catch (...) {
            existingData = json::array();
        }
        inFile.close();
    } else {
        existingData = json::array();
    }

    // Add new student to array
    existingData.push_back(studentJson);

    // Write updated array back to file
    ofstream outFile(filename);
    if (outFile.is_open()) {
        outFile << existingData.dump(4) << endl; // 4 spaces for indentation
        outFile.close();
        cout << "Student data saved successfully!" << endl;
    } else {
        cerr << "Error opening file!" << endl;
    }
}

int main() {
    Student student;

    cout << "Enter student name: ";
    getline(cin, student.name);
    
    cout << "Enter roll number: ";
    cin >> student.rollNumber;
    
    cin.ignore(); // Clear the newline character from the input buffer
    cout << "Enter email ID: ";
    getline(cin, student.email);
    
    cout << "Enter grade: ";
    cin >> student.grade;
    
    cout << "Enter mobile number: ";
    cin >> student.mobileNumber;
    
    cin.ignore(); // Clear the newline character from the input buffer
    cout << "Enter department: ";
    getline(cin, student.department);
    
    cout << "Enter home state: ";
    getline(cin, student.homeState);

    saveStudentData(student, "students.json");

    return 0;
}
