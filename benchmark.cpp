#include "include/gauss.h"
#include "include/gauss_z.h"
#include "include/yakobi.h"
#include "include/utils.h"
#include <iostream>
#include <vector>
#include <fstream>
#include <chrono>
#include <random>
#include <string>
#include <iomanip>

// Генератор случайных чисел
std::random_device rd;
std::mt19937 gen(rd());
std::uniform_real_distribution<double> value_dist(-1.0, 1.0);
std::uniform_real_distribution<double> diag_boost_dist(2.0, 5.0);

// Генерация матрицы с диагональным преобладанием
std::vector<std::vector<double>> generateDiagonallyDominantMatrix(int n) {
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
    
    for (int i = 0; i < n; i++) {
        double row_sum = 0.0;
        
        // Заполняем недиагональные элементы
        for (int j = 0; j < n; j++) {
            if (i != j) {
                A[i][j] = value_dist(gen);
                row_sum += std::abs(A[i][j]);
            }
        }
        
        // Диагональный элемент делаем больше суммы остальных
        A[i][i] = row_sum + diag_boost_dist(gen);
    }
    
    return A;
}

// Генерация случайного вектора b
std::vector<double> generateRandomVector(int n) {
    std::vector<double> b(n);
    for (int i = 0; i < n; i++) {
        b[i] = value_dist(gen) * 10.0; // значения от -10 до 10
    }
    return b;
}

// Проверка, что матрица имеет диагональное преобладание
bool isDiagonallyDominant(const std::vector<std::vector<double>>& A) {
    int n = A.size();
    for (int i = 0; i < n; i++) {
        double diagonal = std::abs(A[i][i]);
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j) {
                sum += std::abs(A[i][j]);
            }
        }
        if (diagonal <= sum) {
            return false;
        }
    }
    return true;
}

// Запись результатов в CSV
void writeToCSV(const std::string& filename, const std::vector<int>& sizes, 
                const std::vector<double>& times, const std::vector<int>& iterations = {}) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Ошибка открытия файла: " << filename << std::endl;
        return;
    }
    
    file << "size,time_ms";
    if (!iterations.empty()) {
        file << ",iterations";
    }
    file << "\n";
    
    for (size_t i = 0; i < sizes.size(); i++) {
        file << sizes[i] << "," << std::fixed << std::setprecision(6) << times[i];
        if (!iterations.empty()) {
            file << "," << iterations[i];
        }
        file << "\n";
    }
    
    file.close();
    std::cout << "Данные записаны в " << filename << std::endl;
}

int main() {
    std::cout << "=== Бенчмарк методов решения СЛАУ ===" << std::endl;
    
    // Создаем папку для результатов
    system("mkdir -p csv");
    
    // Диапазон размеров матриц для тестирования
    std::vector<int> matrix_sizes = {10, 20, 50, 100, 200, 300, 500};
    
    // Векторы для хранения результатов
    std::vector<double> gauss_times;
    std::vector<double> seidel_times;
    std::vector<double> yakobi_times;
    std::vector<int> seidel_iterations;
    std::vector<int> yakobi_iterations;
    
    std::cout << "Размеры матриц для тестирования: ";
    for (int size : matrix_sizes) {
        std::cout << size << " ";
    }
    std::cout << std::endl << std::endl;
    
    // Количество повторений для каждого размера (для усреднения)
    const int repeats = 3;
    
    for (int n : matrix_sizes) {
        std::cout << "Тестирование для размера " << n << "x" << n << "..." << std::endl;
        
        double gauss_total_time = 0.0;
        double seidel_total_time = 0.0;
        double yakobi_total_time = 0.0;
        int seidel_total_iterations = 0;
        int yakobi_total_iterations = 0;
        
        for (int repeat = 0; repeat < repeats; repeat++) {
            // Генерация матрицы и вектора
            auto A = generateDiagonallyDominantMatrix(n);
            auto b = generateRandomVector(n);
            
            // Проверка диагонального преобладания
            if (!isDiagonallyDominant(A)) {
                std::cout << "Предупреждение: сгенерированная матрица не имеет диагонального преобладания!" << std::endl;
            }
            
            // Тестирование метода Гаусса
            auto start = std::chrono::high_resolution_clock::now();
            GaussResult gauss_result = solveGauss(A, b);
            auto end = std::chrono::high_resolution_clock::now();
            double gauss_time = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count() / 1000.0;
            gauss_total_time += gauss_time;
            
            // Тестирование метода Гаусса-Зейделя
            start = std::chrono::high_resolution_clock::now();
            GaussSeidelResult seidel_result = solveGaussSeidel(A, b, 1e-6, 10000);
            end = std::chrono::high_resolution_clock::now();
            double seidel_time = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count() / 1000.0;
            seidel_total_time += seidel_time;
            seidel_total_iterations += seidel_result.iterations;
            
            // Тестирование метода Якоби
            start = std::chrono::high_resolution_clock::now();
            YakobiResult yakobi_result = solveYakobi(A, b, 1e-6, 10000);
            end = std::chrono::high_resolution_clock::now();
            double yakobi_time = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count() / 1000.0;
            yakobi_total_time += yakobi_time;
            yakobi_total_iterations += yakobi_result.iterations;
            
            // Проверка корректности решений
            if (repeat == 0) {
                if (gauss_result.success && seidel_result.success && yakobi_result.success) {
                    // Проверяем, что все методы дают схожие результаты
                    double max_diff_seidel = 0.0;
                    double max_diff_yakobi = 0.0;
                    for (int i = 0; i < n; i++) {
                        max_diff_seidel = std::max(max_diff_seidel, 
                            std::abs(gauss_result.solution[i] - seidel_result.solution[i]));
                        max_diff_yakobi = std::max(max_diff_yakobi, 
                            std::abs(gauss_result.solution[i] - yakobi_result.solution[i]));
                    }
                    
                    if (max_diff_seidel > 1e-4 || max_diff_yakobi > 1e-4) {
                        std::cout << "Предупреждение: решения методов различаются! ";
                        std::cout << "Разница: Гаусс-Зейдель=" << max_diff_seidel;
                        std::cout << ", Якоби=" << max_diff_yakobi << std::endl;
                    }
                } else {
                    std::cout << "Ошибка в одном из методов: ";
                    if (!gauss_result.success) std::cout << "Гаусс ";
                    if (!seidel_result.success) std::cout << "Гаусс-Зейдель ";
                    if (!yakobi_result.success) std::cout << "Якоби ";
                    std::cout << std::endl;
                }
            }
        }
        
        // Усреднение результатов
        gauss_times.push_back(gauss_total_time / repeats);
        seidel_times.push_back(seidel_total_time / repeats);
        yakobi_times.push_back(yakobi_total_time / repeats);
        seidel_iterations.push_back(seidel_total_iterations / repeats);
        yakobi_iterations.push_back(yakobi_total_iterations / repeats);
        
        std::cout << "Среднее время (мс): Гаусс=" << gauss_times.back() 
                  << ", Гаусс-Зейдель=" << seidel_times.back() 
                  << ", Якоби=" << yakobi_times.back() << std::endl;
        std::cout << "Средние итерации: Гаусс-Зейдель=" << seidel_iterations.back() 
                  << ", Якоби=" << yakobi_iterations.back() << std::endl;
        std::cout << std::endl;
    }
    
    // Запись результатов в CSV файлы
    writeToCSV("csv/gauss.csv", matrix_sizes, gauss_times);
    writeToCSV("csv/gauss_z.csv", matrix_sizes, seidel_times, seidel_iterations);
    writeToCSV("csv/yakobi.csv", matrix_sizes, yakobi_times, yakobi_iterations);

    
    return 0;
}