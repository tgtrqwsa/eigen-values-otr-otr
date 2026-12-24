#include "init.h"
#include <fstream>
#include <cstddef>

#define a(i,j) (A[(n)*((i) - 1) + (j) - 1])
#define max(x, y) (((x) < (y)) ? (y) : (x))
#define abs(x) (((x) >= 0) ? ((x)) : (-(x)))

double f(int n, int i, int j, int mode) {
    switch (mode) {
        case 1:
            return n - max(i, j) + 1;
        case 2:
            if(i == j)
                return 2;
            if(abs(i - j) == 1)
                return -1;
            return 0;    
        case 3:
            if(i == j && j == n)
                return 1;
            if(j == n)
                return i;
            if (i == n)
                return j;
            return 0;
        case 4:
            return 1.0/(i+j-1);
        default:
            return 0;
    }
}

void init(vector<double>& A, int n, int mode) {
    A.resize(n*n);
    printf("%d\n", (int) A.size());
    for(int i = 1;i <= n; i++)
        for(int j = 1;j<=n;j++)
            a(i, j) = f(n, i , j, mode);
}

bool init_from_file(vector<double>& A, int n, const char* filename) {
    if(n <= 0)
        return false;

    ifstream in(filename);
    if(!in)
        return false;
    
    vector<double> data(n*n);
    for(int i = 0;i < data.size();i++) 
        if(!(in >> data[i]))
            return false;
    

    A.swap(data);
    printf("123\n");
    return true;
}



