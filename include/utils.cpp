#include "utils.h"
#include <vector>
#include <cmath>

std::vector<double> calculateResidual(const std::vector<std::vector<double>>& A, 
                                    const std::vector<double>& b, 
                                    const std::vector<double>& x) {
    int n = A.size();
    std::vector<double> residual(n, 0.0);
    
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            sum += A[i][j] * x[j];
        }
        residual[i] = b[i] - sum;
    }
    
    return residual;
}

double norm(const std::vector<double>& v) {
    double max_val = 0.0;
    for (double val : v) {
        if (std::abs(val) > max_val) {
            max_val = std::abs(val);
        }
    }
    return max_val;
}