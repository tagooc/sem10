#ifndef UTILS_H
#define UTILS_H

#include <vector>

std::vector<double> calculateResidual(const std::vector<std::vector<double>>& A, 
                                    const std::vector<double>& b, 
                                    const std::vector<double>& x);
double norm(const std::vector<double>& v);

#endif