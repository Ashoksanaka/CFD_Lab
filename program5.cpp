#include <iostream>
#include <fstream>
#include <string>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::ordered_json;

void displayStudentData(const json& student) {
    cout << "\n=== Student Details ===" << endl;
    cout << "Name: " << student["Name"] << endl;
    cout << "Roll Number: " << student["RollNumber"] << endl;
    cout << "Email ID: " << student["EmailID"] << endl;
    cout << "Grade: " << student["Grade"] << endl;
    cout << "Mobile Number: " << student["MobileNumber"] << endl;
    cout << "Department: " << student["Department"] << endl;
    cout << "Home State: " << student["HomeState"] << endl;
    cout << "=====================" << endl;
}

int main() {
    string filename = "students.json";
    string searchRollNumber;
    
    cout << "Enter roll number to search: ";
    cin >> searchRollNumber;
    
    // Read the JSON file
    ifstream inFile(filename);
    if (!inFile.is_open()) {
        cerr << "Error: Could not open file " << filename << endl;
        return 1;
    }
    
    try {
        json studentsData;
        inFile >> studentsData;
        inFile.close();
        
        bool found = false;
        
        // Search for the student with matching roll number
        for (const auto& student : studentsData) {
            if (student.contains("RollNumber") && 
                student["RollNumber"] == searchRollNumber) {
                displayStudentData(student);
                found = true;
                break;
            }
        }
        
        if (!found) {
            cout << "No student found with roll number: " << searchRollNumber << endl;
        }
        
    } catch (const exception& e) {
        cerr << "Error reading JSON file: " << e.what() << endl;
        return 1;
    }
    
    return 0;
}
