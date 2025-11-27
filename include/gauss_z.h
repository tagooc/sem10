#ifndef GAUSS_Z_H
#define GAUSS_Z_H

#include <vector>
#include <string>

struct GaussSeidelResult {
    std::vector<double> solution;
    bool success;
    int iterations;
    double residual;
    double accuracy;
    std::string message;
};

GaussSeidelResult solveGaussSeidel(const std::vector<std::vector<double>>& A, 
                                  const std::vector<double>& b, 
                                  double tolerance = 1e-6, 
                                  int max_iterations = 1000,
                                  const std::vector<double>& initial_guess = std::vector<double>());


bool isConvergenceGuaranteed(const std::vector<std::vector<double>>& A);

#endif