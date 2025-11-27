#include "gauss.h"
#include <vector>
#include <cmath>
#include <string>
#include <stdexcept>
#include <iostream>
#include "utils.h"

const double EPS_MIN = 1e-20;
const double EPS_ACCURACY = 1e-9;
const double MAX_ALLOWED_VALUE = 1e12;

GaussResult solveGauss(std::vector<std::vector<double>> A, std::vector<double> b) {
    int n = A.size();
    GaussResult result;
    result.success = false;
    
    // Проверка входных данных
    if (n == 0) {
        result.message = "Пустая система";
        return result;
    }
    
    if (A[0].size() != n) {
        result.message = "Неквадратная матрица";
        return result;
    }
    
    if (b.size() != n) {
        result.message = "Несовместимые размеры A и b";
        return result;
    }
    
    // Прямой ход
    for (int k = 0; k < n; k++) {
        // Выбор ведущего элемента
        int pivot_row = k;
        double max_val = std::abs(A[k][k]);
        
        for (int i = k + 1; i < n; i++) {
            if (std::abs(A[i][k]) > max_val) {
                max_val = std::abs(A[i][k]);
                pivot_row = i;
            }
        }
        
        // Перестановка строк
        if (pivot_row != k) {
            std::swap(A[k], A[pivot_row]);
            std::swap(b[k], b[pivot_row]);
        }
        
        // Проверка ведущего элемента
        if (std::abs(A[k][k]) < EPS_MIN) {
            result.message = "Матрица близка к вырожденной";
            result.solution = std::vector<double>(n, 0.0);
            return result;
        }
        
        // Нормировка k-й строки
        double pivot = A[k][k];
        for (int j = k; j < n; j++) {
            A[k][j] /= pivot;
        }
        b[k] /= pivot;
        
        // Обнуление элементов под диагональю
        for (int i = k + 1; i < n; i++) {
            double multiplier = A[i][k];
            for (int j = k; j < n; j++) {
                A[i][j] -= multiplier * A[k][j];
            }
            b[i] -= multiplier * b[k];
        }
    }
    
    // Обратный ход
    result.solution.resize(n);
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += A[i][j] * result.solution[j];
        }
        
        if (std::abs(A[i][i]) < EPS_MIN) {
            if (std::abs(b[i] - sum) < EPS_ACCURACY) {
                result.solution[i] = 0.0; // Выбираем частное решение
            } else {
                result.message = "Система несовместна в строке " + std::to_string(i);
                result.success = false;
                return result;
            }
        } else {
            result.solution[i] = (b[i] - sum) / A[i][i];
        }
        
        // Проверка на переполнение
        if (std::abs(result.solution[i]) > MAX_ALLOWED_VALUE) {
            result.message = "Возможное переполнение в x[" + std::to_string(i) + "]";
            result.success = false;
            return result;
        }
    }
    
    // Проверка решения
    std::vector<double> residual = calculateResidual(A, b, result.solution);
    result.residual = norm(residual);
    
    if (result.residual < EPS_ACCURACY) {
        result.message = "Решение найдено с точностью " + std::to_string(EPS_ACCURACY);
        result.success = true;
    } else {
        result.message = "Большая невязка. Решение может быть неточным";
        result.success = true; // Все равно возвращаем решение
    }
    
    return result;
}



