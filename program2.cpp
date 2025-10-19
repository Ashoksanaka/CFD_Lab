#include<iostream>
using namespace std;
int maximum(int num1, int num2, int num3){
    int max;
    if(num1 > num2 && num1 > num3){
        max = num1;
    }
    else if(num2 > num1 && num2 > num3){
        max = num2;
    }
    else{
        max = num3;
    }
    return max;
}
int minimum(int num1, int num2, int num3){
    int min;
    if(num1 < num2 && num1 < num3){
        min = num1;
    }
    else if(num2 < num1 && num2 < num3){
        min = num2;
    }
    else{
        min = num3;
    }
    return min;
}

int main(){
    int num1, num2, num3;
    cout<<"Enter three numbers:"<<endl;
    cin>>num1>>num2>>num3;
    int max = maximum(num1,num2,num3);
    int min = minimum(num1,num2,num3);
    cout<<"Maximum number: "<<max<<endl;
    cout<<"Minimum number: "<<min<<endl;
    cout<<"Product of minimum and maximum numbers: "<<max * min<<endl;
    cout<<"Sum of minimum and maximum numbers: "<<max + min<<endl;
    cout<<"Difference between maximum and minimum numbers: "<<max - min<<endl;
    cout<<"Ratio of maximum to minimum numbers: "<<(float)max / min<<endl;
    return 0;
}
