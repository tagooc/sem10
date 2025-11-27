#include "gauss_z.h"
#include "utils.h"
#include <vector>
#include <cmath>
#include <string>
#include <stdexcept>
#include <iostream>
#include <limits>

GaussSeidelResult solveGaussSeidel(const std::vector<std::vector<double>>& A, 
                                  const std::vector<double>& b, 
                                  double tolerance, 
                                  int max_iterations,
                                  const std::vector<double>& initial_guess) {
    
    int n = A.size();
    GaussSeidelResult result;
    result.success = false;
    result.iterations = 0;
    result.accuracy = 0.0;
    result.residual = 0.0;
    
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
    
    // Проверка диагональных элементов
    for (int i = 0; i < n; i++) {
        if (std::abs(A[i][i]) < 1e-15) {
            result.message = "Нулевой диагональный элемент в строке " + std::to_string(i);
            return result;
        }
    }
    
    // Инициализация начального приближения
    std::vector<double> x_current;
    if (initial_guess.empty()) {
        x_current = std::vector<double>(n, 0.0);
    } else {
        if (initial_guess.size() != n) {
            result.message = "Неверный размер начального приближения";
            return result;
        }
        x_current = initial_guess;
    }
    
    std::vector<double> x_previous = x_current;
    
    // Итерационный процесс
    for (int iter = 0; iter < max_iterations; iter++) {
        result.iterations = iter + 1;
        
        // Обновление каждой компоненты решения
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            
            // Сумма элементов до диагонали (используем уже обновленные значения)
            for (int j = 0; j < i; j++) {
                sum += A[i][j] * x_current[j];
            }
            
            // Сумма элементов после диагонали (используем значения с предыдущей итерации)
            for (int j = i + 1; j < n; j++) {
                sum += A[i][j] * x_previous[j];
            }
            
            // Вычисление нового значения
            x_current[i] = (b[i] - sum) / A[i][i];
            
            // Проверка на NaN и бесконечность
            if (std::isnan(x_current[i]) || std::isinf(x_current[i])) {
                result.solution = x_current;
                result.message = "Расходимость обнаружена на итерации " + std::to_string(iter + 1) + 
                                " в переменной x[" + std::to_string(i) + "]";
                result.success = false;
                return result;
            }
        }
        
        // Проверка точности по изменению решения
        double max_change = 0.0;
        for (int i = 0; i < n; i++) {
            double change = std::abs(x_current[i] - x_previous[i]);
            if (change > max_change) {
                max_change = change;
            }
        }
        
        // Вычисление невязки
        std::vector<double> residual = calculateResidual(A, b, x_current);
        double current_residual = norm(residual);
        result.residual = current_residual;
        result.accuracy = max_change;
        
        // Проверка критериев остановки
        if (max_change < tolerance && current_residual < tolerance) {
            result.success = true;
            result.solution = x_current;
            result.message = "Сходимость достигнута за " + std::to_string(iter + 1) + " итераций";
            return result;
        }
        
        // Подготовка к следующей итерации
        x_previous = x_current;
    }
    
    // Если превышено максимальное количество итераций
    result.solution = x_current;
    result.message = "Превышено максимальное количество итераций (" + 
                    std::to_string(max_iterations) + "). Точность: " + 
                    std::to_string(result.accuracy) + ", невязка: " + 
                    std::to_string(result.residual);
    result.success = false;
    
    return result;
}

bool isConvergenceGuaranteed(const std::vector<std::vector<double>>& A) {
    int n = A.size();
    
    // Проверка строгого диагонального преобладания
    bool strictly_diagonally_dominant = true;
    for (int i = 0; i < n; i++) {
        double diagonal = std::abs(A[i][i]);
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j) {
                sum += std::abs(A[i][j]);
            }
        }
        if (diagonal <= sum) {
            strictly_diagonally_dominant = false;
            break;
        }
    }
    
    if (strictly_diagonally_dominant) {
        return true;
    }
    
    // Проверка симметричности
    bool symmetric = true;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (std::abs(A[i][j] - A[j][i]) > 1e-10) {
                symmetric = false;
                break;
            }
        }
        if (!symmetric) break;
    }
    
    return symmetric;
}