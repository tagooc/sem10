#include "yakobi.h"
#include "utils.h"
#include <vector>
#include <cmath>
#include <string>
#include <stdexcept>
#include <iostream>

YakobiResult solveYakobi(const std::vector<std::vector<double>>& A, 
                        const std::vector<double>& b, 
                        double tolerance, 
                        int max_iterations,
                        const std::vector<double>& initial_guess) {
    
    int n = A.size();
    YakobiResult result;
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
    
    std::vector<double> x_next(n, 0.0);
    
    // Итерационный процесс
    for (int iter = 0; iter < max_iterations; iter++) {
        result.iterations = iter + 1;
        
        // Обновление каждой компоненты решения (используем только значения с предыдущей итерации)
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            
            // Сумма всех недиагональных элементов (используем значения с предыдущей итерации)
            for (int j = 0; j < n; j++) {
                if (i != j) {
                    sum += A[i][j] * x_current[j];
                }
            }
            
            // Вычисление нового значения
            x_next[i] = (b[i] - sum) / A[i][i];
            
            // Проверка на NaN и бесконечность
            if (std::isnan(x_next[i]) || std::isinf(x_next[i])) {
                result.solution = x_next;
                result.message = "Расходимость обнаружена на итерации " + std::to_string(iter + 1) + 
                                " в переменной x[" + std::to_string(i) + "]";
                result.success = false;
                return result;
            }
        }
        
        // Проверка точности по изменению решения
        double max_change = 0.0;
        for (int i = 0; i < n; i++) {
            double change = std::abs(x_next[i] - x_current[i]);
            if (change > max_change) {
                max_change = change;
            }
        }
        
        // Вычисление невязки
        std::vector<double> residual = calculateResidual(A, b, x_next);
        double current_residual = norm(residual);
        result.residual = current_residual;
        result.accuracy = max_change;
        
        // Проверка критериев остановки
        if (max_change < tolerance && current_residual < tolerance) {
            result.success = true;
            result.solution = x_next;
            result.message = "Сходимость достигнута за " + std::to_string(iter + 1) + " итераций";
            return result;
        }
        
        // Подготовка к следующей итерации
        x_current = x_next;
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