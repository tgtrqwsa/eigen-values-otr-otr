#include "utils.h"
#include "init.h"
#include <chrono>
#include <cstdlib>

int main(int argc, char* argv[]) {
    if(argc != 5 && argc != 6)
        return 1;

    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    double eps = atof(argv[3]);
    int mode = atoi(argv[4]);
    int thread_count = atoi(argv[5]);
    printf("n=%d, m=%d, eps=%g, mode=%d, threads=%d\n", n, m, eps, mode, thread_count);

    vector<double> A;
    if (mode == 0) {
        if(argc != 7) 
            return 2;
        if(!init_from_file(A, n, argv[6])) 
            return 2;
    }
    else {
        init(A, n, mode);
    }
    print_matrix(A, n, n, m);

    vector<double> A_orig = A;

    auto start = chrono::steady_clock::now();
    vector<double> eigen_values = treads_qr_algorithm(A, n, m, eps);
    auto end = chrono::steady_clock::now();

    auto passed = chrono::duration_cast<chrono::milliseconds>(end - start);
    printf("%ld\n", (long) passed.count());

    int show = (m < (int)eigen_values.size()) ? m : (int)eigen_values.size();
    printf("Eigenvalues:\n");
    for(int i = 0; i < show; i++)
        printf("%f\n", eigen_values[i]);

    printf("Nevyazka 1: %f\n", nevyzka_1(A_orig, eigen_values, n));
    printf("Nevyazka 2: %f\n", nevyzka_2(A_orig, eigen_values, n));

    return 0;
}
