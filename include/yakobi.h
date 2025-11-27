#ifndef YAKOBI_H
#define YAKOBI_H

#include <vector>
#include <string>

struct YakobiResult {
    std::vector<double> solution;
    bool success;
    int iterations;
    double residual;
    double accuracy;
    std::string message;
};

YakobiResult solveYakobi(const std::vector<std::vector<double>>& A, 
                        const std::vector<double>& b, 
                        double tolerance = 1e-6, 
                        int max_iterations = 1000,
                        const std::vector<double>& initial_guess = std::vector<double>());

#endif