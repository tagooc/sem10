#include "include/gauss.h"
#include "include/gauss_z.h"
#include "include/yakobi.h"
#include "include/utils.h"
#include <iostream>
#include <vector>
#include <iomanip>

int main() {
    std::cout << "=== Решение СЛАУ методами Гаусса, Гаусса-Зейделя и Якоби ===" << std::endl;

    // // Исходная система уравнений
    // std::vector<std::vector<double>> A = {
    //     {1.00, 2.00, 1.00},
    //     {2.00, -1.00, 3.00},
    //     {3.00, 1.00, 4.00}
    // };
    // std::vector<double> b = {7.00, 16.00, 23.00};

    std::vector<std::vector<double>> A = {
        {10.00, 1.00, 2.00},
        {1.00, 8.00, 1.00},
        {2.00, 1.00, 12.00}
    };
    std::vector<double> b = {7.00, 16.00, 23.00};
    
    // Вывод исходной системы
    std::cout << "Матрица A:" << std::endl;
    for (const auto& row : A) {
        for (double val : row) {
            std::cout << std::setw(8) << val << " ";
        }
        std::cout << std::endl;
    }
    
    std::cout << "Вектор b: ";
    for (double val : b) {
        std::cout << val << " ";
    }
    std::cout << std::endl << std::endl;

    // Проверка условий сходимости
    std::cout << "Проверка условий сходимости: ";
    if (isConvergenceGuaranteed(A)) {
        std::cout << "сходимость гарантирована" << std::endl;
    } else {
        std::cout << "сходимость НЕ гарантирована" << std::endl;
    }
    std::cout << std::endl;

    // Решение методом Гаусса
    std::cout << "--- Метод Гаусса ---" << std::endl;
    GaussResult gauss_result = solveGauss(A, b);
    
    if (gauss_result.success) {
        std::cout << "Решение найдено:" << std::endl;
        for (int i = 0; i < gauss_result.solution.size(); i++) {
            std::cout << "x[" << i << "] = " << std::setprecision(8) << gauss_result.solution[i] << std::endl;
        }
        std::cout << "Невязка: " << gauss_result.residual << std::endl;
        std::cout << gauss_result.message << std::endl;
    } else {
        std::cout << "Ошибка: " << gauss_result.message << std::endl;
    }
    
    std::cout << std::endl;

    // Решение методом Гаусса-Зейделя
    std::cout << "--- Метод Гаусса-Зейделя ---" << std::endl;
    
    GaussSeidelResult seidel_result = solveGaussSeidel(A, b, 1e-6, 1000, {0.0, 0.0, 0.0});
    
    std::cout << "Количество итераций: " << seidel_result.iterations << std::endl;
    std::cout << "Достигнутая точность: " << seidel_result.accuracy << std::endl;
    std::cout << "Невязка: " << seidel_result.residual << std::endl;
    
    if (seidel_result.success) {
        std::cout << "Решение найдено:" << std::endl;
        for (int i = 0; i < seidel_result.solution.size(); i++) {
            std::cout << "x[" << i << "] = " << std::setprecision(8) << seidel_result.solution[i] << std::endl;
        }
        std::cout << seidel_result.message << std::endl;
    } else {
        std::cout << "Ошибка: " << seidel_result.message << std::endl;
    }
    
    std::cout << std::endl;

    // Решение методом Якоби
    std::cout << "--- Метод Якоби ---" << std::endl;
    
    YakobiResult yakobi_result = solveYakobi(A, b, 1e-6, 1000, {0.0, 0.0, 0.0});
    
    std::cout << "Количество итераций: " << yakobi_result.iterations << std::endl;
    std::cout << "Достигнутая точность: " << yakobi_result.accuracy << std::endl;
    std::cout << "Невязка: " << yakobi_result.residual << std::endl;
    
    if (yakobi_result.success) {
        std::cout << "Решение найдено:" << std::endl;
        for (int i = 0; i < yakobi_result.solution.size(); i++) {
            std::cout << "x[" << i << "] = " << std::setprecision(8) << yakobi_result.solution[i] << std::endl;
        }
        std::cout << yakobi_result.message << std::endl;
    } else {
        std::cout << "Ошибка: " << yakobi_result.message << std::endl;
    }
    
    std::cout << std::endl;

    // Сравнение решений всех методов
    std::cout << "--- Сравнение решений всех методов ---" << std::endl;
    if (gauss_result.success) {
        std::cout << "Метод Гаусса: ";
        for (int i = 0; i < gauss_result.solution.size(); i++) {
            std::cout << "x[" << i << "]=" << std::setprecision(6) << gauss_result.solution[i] << " ";
        }
        std::cout << std::endl;
    }
    
    if (seidel_result.success) {
        std::cout << "Гаусса-Зейделя: ";
        for (int i = 0; i < seidel_result.solution.size(); i++) {
            std::cout << "x[" << i << "]=" << std::setprecision(6) << seidel_result.solution[i] << " ";
        }
        std::cout << std::endl;
    }
    
    if (yakobi_result.success) {
        std::cout << "Метод Якоби: ";
        for (int i = 0; i < yakobi_result.solution.size(); i++) {
            std::cout << "x[" << i << "]=" << std::setprecision(6) << yakobi_result.solution[i] << " ";
        }
        std::cout << std::endl;
    }

    return 0;
}