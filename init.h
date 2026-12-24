#include <vector>

using namespace std;

double f(int n, int i, int j, int mode);

void init(vector<double>& A, int n, int mode);

bool init_from_file(vector<double>& A, int n, const char* filename);
