#ifndef GAUSS_H
#define GAUSS_H

#include <string>
#include <vector>

struct GaussResult {
    std::vector<double> solution;
    bool success;
    double residual;
    std::string message;
};

GaussResult solveGauss(std::vector<std::vector<double>> A, std::vector<double> b);



#endif