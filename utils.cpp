#include "utils.h"
#include <pthread.h>
#include <atomic>

#define a(i,j) (A[(n)*((i) - 1) + (j) - 1])
#define b(i,j) (B[(n)*((i) - 1) + (j) - 1])
#define c(i,j) (C[(n)*((i) - 1) + (j) - 1])
#define r(i,j) (ret[(n)*((i) - 1) + (j) - 1])

const vector<double> N = {0, 0};


vector<double> unit_(int n) {
    vector<double> E(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        E[i * n + i] = 1.0;
    }
    return E;
}

void print_matrix(vector<double>& A, int l, int n, int m) {
    if(A.size() != (size_t)l*n) {
        printf("nepravilnaya matrix -- %d\n", (int) A.size());
        return ;
    }
    int rows = (m < l) ? m : l;
    int cols = (m < n) ? m : n;
    for(int i = 1;i<=rows;i++) {
        for(int j = 1;j<cols;j++) {
            printf("%f ", a(i, j));
        }
        if(cols > 0)
            printf("%f\n", a(i, cols));
        else
            printf("\n");
    }
    printf("\n");
}

vector<double> multiply_matrix(vector<double>& A, vector<double>& B, int n) {
    vector<double> ret(n * n, 0.0);
    for(int i = 1; i <= n; ++i) {
        for(int j = 1; j <= n; ++j) {
            double sum = 0.0;
            for(int k = 1; k <= n; ++k)
                sum += a(i, k) * b(k, j);
            r(i, j) = sum;
        }
    }
    return ret;
}



double nevyzka_1(vector<double>& A, vector<double>& eig_vals, int n) {
    double ret = 0;
    
    for(int i = 1;i <=n;i++) 
        ret += a(i,i) - eig_vals[i-1];
    
    return abs(ret);
}

double nevyzka_2(vector<double>& A, vector<double>& eig_vals, int n) {
    double ret = 0;

    for(int i =1;i<=n;i++) {
        for(int j = 1;j<=n;j++) 
            ret += a(i,j) *a(i,j);
        
        ret -= eig_vals[i-1] * eig_vals[i-1];
    }

    return abs(ret);
}


double norm_inf(vector<double>& A, int n) {
    double max_ret= 0;

    for(int i = 1;i<=n;i++) {
        double temp = 0;
        for(int j = 1;j<=n;j++) 
            temp += abs(a(i, j));
        
        max_ret = max(max_ret, temp);
    }
    return max_ret;
}


struct GeneralContext {
    vector<double>& A;
    vector<double>& ret;
    vector<double> temp;
    int size;
    int tread_count;

    double err;

    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t cond = PTHREAD_COND_INITIALIZER;
    int arrived = 0;

    int generation = 0;

    GeneralContext(vector<double>& A, vector<double>& Q_, int n, int m, double eps)
        : A(A), ret(Q_), size(n), tread_count(m)
    {
        err = eps* norm_inf(A, n);
    }
};

struct Context {
    GeneralContext &gc;    
    int tread_ind;

    Context(GeneralContext &gc, int ind):gc(gc), tread_ind(ind)
    {}
};


void barrier(Context& ctx) {
    pthread_mutex_lock(&ctx.gc.lock);
    int gen = ctx.gc.generation;

    ctx.gc.arrived++;
    if(ctx.gc.arrived == ctx.gc.tread_count + 1) {
        ctx.gc.arrived = 0;

        ctx.gc.generation++;
        pthread_cond_broadcast(&ctx.gc.cond);
    } 
    else 
        while(gen == ctx.gc.generation)
            pthread_cond_wait(&ctx.gc.cond, &ctx.gc.lock);
    
    pthread_mutex_unlock(&ctx.gc.lock);
}

double norma_sq(vector<double>& v, int n) {
    double sum = 0;

    for(int i = 0;i<n;i++)
        sum += v[i]*v[i];
    return sum;
}


void otr_vector(vector<double>& a, int n) {
    if(n == 0)
        return ;
    double norm = norma_sq(a, n);

    if(norm == 0)
        return ;
    vector<double> x = a;
    x[0] -= sqrt(norm);
    
    norm -= a[0]*a[0];
    norm += x[0]*x[0];
    if(norm == 0) {
        a = x;
        return ;
    }
    norm = sqrt(norm);
    for(int j = 0;j<n;j++)
        x[j] = x[j]/norm;
    a = x;
}


// void reflect_to_upper_hessenberg(vector<double>& A, int n) {
//     if(A.size() != n*n)
//         return ;
//     vector<double> temp(n-1);
//     double scalar = 0;
//     for(int k = 1;k<=n-2;k++) {
//         for(int i = 0;i < n-k;i++) 
//             temp[i] = a(k+i+1, k);
//         a(k + 1, k) = sqrt(norma_sq(temp, n - k));
//         otr_vector(temp, n - k);
//         for(int j = k + 2;j<=n;j++)
//             a(j, k) = 0;
//         for(int j = k + 1;j<=n;j++) {
//             scalar = 0;
//             for(int i = k + 1;i<=n;i++)
//                 scalar += temp[i - k - 1] * a(i, j);
//             for(int i = k + 1;i<=n;i++)
//                 a(i, j) -= 2 * temp[i - k -1] * scalar;
//         }
//         for(int j = 1;j<=n;j++) {
//             scalar = 0;
//             for(int i = k + 1;i <= n;i++)
//                 scalar += temp[i - k - 1] * a(j, i);
//             for(int i = k + 1;i<=n;i++)
//                 a(j, i) -= 2 * temp[i - k -1] * scalar;
//         }
//     }
// }
// void QR_decompose(vector<double>& A, vector<double>& Q_, int n) {
//     Q_.resize(2*n);
//     for(int k = 1;k<=n-1;k++) {
//         if(a(k + 1, k) == 0.0) 
//             continue;     
//         double norm = sqrt(a(k, k)*a(k, k) + a(k + 1, k)*a(k + 1, k));
//         double v1 = a(k, k) - norm;
//         double v2 = a(k + 1, k);
//         double vnorm = sqrt(v1*v1 + v2*v2);
//         v1 /= vnorm;
//         v2 /= vnorm;
//         Q_[(k-1)*2] = v1;
//         Q_[(k-1)*2 + 1] = v2;
//         for(int j = k;j<=n;j++) {
//             double scalar = v1*a(k, j) + v2*a(k + 1, j);
//             a(k, j) -= 2*v1*scalar;
//             a(k + 1, j) -= 2*v2*scalar;
//         }
//         a(k, k) = norm;
//         a(k + 1, k) = 0.0;
//     }
// }
// /*A - она же R*/
// void RQ_multiply(vector<double>& A, vector<double>& Q_, int n) {
//     for(int k =1;k<=n-1;k++) {
//         for(int i = 1;i<=n;i++) {
//             double scalar  = Q_[2*(k-1)]*a(i,k) + Q_[2*k-1]*a(i, k +1);
//             a(i, k) -= 2*scalar* Q_[2*(k-1)];
//             a(i, k + 1) -= 2*scalar *Q_[2*k-1];
//         }
//     }
// }
// vector<double> main_fun(vector<double>& A_, int n, int count) {
//     vector<double> A = A_;
//     reflect_to_upper_hessenberg(A, n);
//     vector<double> Q_;
//     for(int i = 0;i< count;i++) {
//         QR_decompose(A, Q_, n);
//         RQ_multiply(A, Q_, n);
//     }
//     vector<double> eigen_values(n);
//     for(int j = 0;j<n;j++)
//         eigen_values[j] = a(j+1, j+1);
//     return eigen_values;
// }

void* qr_worker_(void *args) {
    Context* ctx = (Context*) args;

    vector<double>& A = ctx->gc.A;
    vector<double>& temp = ctx->gc.temp;
    int n = ctx->gc.size;
    int m = ctx->gc.tread_count;
    int tid = ctx->tread_ind;

    double eps = ctx->gc.err;

    for(int k = 1;k<=n-2;k++) {
        if(tid == 0) {
            for(int i = 0;i < n-k;i++) 
                temp[i] = a(k+i+1, k);

            a(k + 1, k) = sqrt(norma_sq(temp, n - k));

            otr_vector(temp, n - k);

            for(int j = k + 2;j<=n;j++)
                a(j, k) = 0;
        }

        barrier(*ctx);

        int len = n - k;
        int base = len / m;

        int begin, end;
        if(tid < m) {
            begin = k + 1 + tid * base;
            end = k + 1 + (tid + 1) * base;
        }
        else {
            begin = k + 1 + m * base;
            end = n + 1;
        }

        for(int j = begin;j < end;j++) {
            double scalar = 0;

            for(int i = k + 1;i<=n;i++)
                scalar += temp[i - k - 1] * a(i, j);
            for(int i = k + 1;i<=n;i++)
                a(i, j) -= 2 * temp[i - k - 1] * scalar;
        }

        barrier(*ctx);

        base = n / m;
        if(tid < m) {
            begin = tid * base + 1;
            end = (tid + 1) * base + 1;
        } 
        else {
            begin = m * base + 1;
            end = n + 1;
        }

        for(int j = begin;j < end;j++) {
            double scalar = 0;

            for(int i = k + 1;i<=n;i++)
                scalar += temp[i - k - 1] * a(j, i);
            for(int i = k + 1;i<=n;i++)
                a(j, i) -= 2 * temp[i - k - 1] * scalar;
        }

        barrier(*ctx);
    }

    vector<double>& Q_ = ctx->gc.ret;

    if(tid == 0)
        Q_.assign(2*n, 0.0);

    barrier(*ctx);

    for(int l = n;l>2;l--) {
        double shift = 0;
        int count  =0;
        while(abs(a(l, l-1)) >= eps && count < 1000) {
            count++;
            if(tid == 0) {
                double p = a(l - 1, l - 1), q = a(l - 1, l);
                double r = a(l, l - 1), s = a(l, l);
                double half = 0.5 * (p + s);
                double d = 0.5 * (p - s);
                double disc = d * d + q * r;
                if(disc >= 0.0) {
                    double root = sqrt(disc);
                    double l1 = half + root;
                    double l2 = half - root;
                    shift = (fabs(l1 - s) < fabs(l2 - s)) ? l1 : l2;
                } else {
                    shift = s;
                }
                for(int i = 1;i<=l;i++)
                    a(i,i) -= shift;
            }
            barrier(*ctx);
            for(int k = 1;k<=l-1;k++) {
                bool skip = (a(k + 1, k) == 0.0);

                if(skip) {
                    if(tid == 0) {
                        Q_[(k-1)*2] = 0.0;
                        Q_[(k-1)*2 + 1] = 0.0;
                    }
                    barrier(*ctx);
                    continue;
                }

                if(tid == 0) {
                    double norm = sqrt(a(k, k)*a(k, k) + a(k + 1, k)*a(k + 1, k));
                    double v1 = a(k, k) - norm;
                    double vnorm = sqrt(v1*v1 + a(k + 1, k)*a(k + 1, k));
                    Q_[(k-1)*2] = v1 / vnorm;
                    Q_[(k-1)*2 + 1] = a(k + 1, k) / vnorm;

                    a(k, k) = norm;
                }

                barrier(*ctx);

                int len = l - k;
                int base = len / m;

                int begin, end;
                if(tid < m) {
                    begin = k + 1 + tid * base;
                    end = k + 1 + (tid + 1) * base;
                }
                else {
                    begin = k + 1 + m * base;
                    end = l + 1;
                }

                for(int j = begin;j < end;j++) {
                    double scalar = Q_[(k-1)*2]*a(k, j) + Q_[(k-1)*2 + 1]*a(k + 1, j);
                    a(k, j) -= 2*Q_[(k-1)*2]*scalar;
                    a(k + 1, j) -= 2*Q_[(k-1)*2 + 1]*scalar;
                }

                if(tid == 0)
                    a(k + 1, k) = 0.0;
                barrier(*ctx);
            }


            barrier(*ctx);

            for(int k = 1;k <=l-1;k++) {
                int base = l/m;

                int begin, end;
                if(tid < m) {
                    begin = tid * base + 1;
                    end = (tid + 1) * base + 1;
                }
                else {
                    begin = m * base + 1;
                    end = l + 1;
                }

                for(int i = begin;i <end;i++) {
                    double scalar = Q_[2*(k-1)]*a(i, k) + Q_[2*k-1]*a(i, k + 1);

                    a(i, k) -= 2*scalar*Q_[2*(k-1)];
                    a(i, k + 1) -= 2*scalar*Q_[2*k-1];
                }

                barrier(*ctx);
            }

            if(tid == 0) {
                for(int i = 1;i<=l;i++)
                    a(i,i) += shift;
            }
            barrier(*ctx);
        }
    }

    return NULL;
}

vector<double> treads_qr_algorithm(vector<double>& A, int n, int m, double eps) {
    if(n <= 0 || A.size() != (size_t)(n * n))
        return {};

    if(m <= 0)
        m = 1;
    if(m > n)
        m = n;

    int thread_count = m + 1;

    vector<double> Q_;
    Q_.assign(2*n, 0.0);
    GeneralContext gc(A, Q_, n, m, eps);
    gc.temp.assign(n > 1 ? n - 1 : 0, 0.0);

    vector<pthread_t> threads(thread_count);
    vector<Context> ctxs;
    ctxs.reserve(thread_count);

    for(int t = 0; t < thread_count; t++) {
        ctxs.emplace_back(gc, t);
        pthread_create(&threads[t], NULL, qr_worker_, &ctxs[t]);
    }

    for(int t = 0; t < thread_count; t++)
        pthread_join(threads[t], NULL);

    vector<double> eigen_values(n);
    if(n == 1) {
        eigen_values[0] = a(1, 1);
        return eigen_values;
    }

    for(int j = 2; j < n; j++)
        eigen_values[j] = a(j+1, j+1);

    double p = a(1, 1), q = a(1, 2);
    double r = a(2, 1), s = a(2, 2);
    double half = 0.5 * (p + s);
    double d = 0.5 * (p - s);
    double disc = d * d + q * r;

    if(disc >= 0.0) {
        double root = sqrt(disc);
        eigen_values[0] = half + root;
        eigen_values[1] = half - root;
    } else {
        eigen_values[0] = half;
        eigen_values[1] = half;
    }
    return eigen_values;
}
