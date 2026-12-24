#include <vector>
#include <cmath>
#include <cstring>
#include <cstdio>

using namespace std;

vector<double> unit_(int n);

void print_matrix(vector<double>& A, int l, int n, int m);

vector<double> multiply_matrix(vector<double>& A, vector<double>& B, int n);

double nevyzka_1(vector<double>& A, vector<double>& eig_vals, int n);
double nevyzka_2(vector<double>& A, vector<double>& eig_vals, int n);

double norm_inf(vector<double>& A, int n);

double norma_sq(vector<double>& v, int n);

void otr_vector(vector<double>& a, int n);

// void reflect_to_upper_hessenberg(vector<double>& A, int n);

void* qr_worker_(void* args);
vector<double> treads_qr_algorithm(vector<double>& A, int n, int m, double eps);

// void QR_decompose(vector<double>& A, vector<double>& Q, int n);

// void RQ_multiply(vector<double>& A, vector<double>& Q, int n);

// vector<double> main_fun(vector<double>& A_, int n, int count);
