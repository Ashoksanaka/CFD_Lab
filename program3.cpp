#include<iostream>
#include<random>
#include<fstream>
using namespace std;
int main(){
    int length;
    cout<<"How many random numbers do you want to generate ?"<<endl;
    cin>>length;
    int arr[length - 1];
    random_device rd; // Obtain a random number from hardware
    mt19937 gen(rd()); // Seed the generator
    uniform_int_distribution<> dis(1, length*10); // define the range
    
    // generating and storing random numbers into an array
    for(int i = 0; i < length; i++){
        arr[i] = dis(gen);
    }
    
    // create a text file to store output
    ofstream outFile("program3.txt");

    // write generated random numbers into file
    outFile<<length<<endl;
    for(int i = 0;i < length;i++){
        outFile<<arr[i]<<endl;
    }
    outFile<<endl;
    // sorting the array in ascending order to find min and max
    for(int i = 0;i < length;i++){
        for(int j = i + 1; j < length; j++){
            if(arr[i] > arr[j]){
                int temp = arr[i];
                arr[i] = arr[j];
                arr[j] = temp;
            }
        }
    }
    int max = arr[length - 1]; // max number
    int min = arr[0]; // min number

    // append all other data into the file
    outFile<<"Maximum Number: "<<max<<endl;
    outFile<<"Minimum Number: "<<min<<endl;
    outFile<<"product: "<<max * min<<endl;
    outFile<<"sum: "<<max + min<<endl;
    outFile<<"difference: "<<max - min<<endl;
    outFile<<"ratio: "<< (float)max / min<<endl;

    // close the file
    outFile.close();
    return 0;
}
