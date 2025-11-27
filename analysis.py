import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Загружаем данные
df_gauss = pd.read_csv('csv/gauss.csv')
df_seidel = pd.read_csv('csv/gauss_z.csv')
df_yakobi = pd.read_csv('csv/yakobi.csv')

# Создаем фигуру с двумя подграфиками
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# График 1: Линейная шкала
ax1.plot(df_gauss['size'], df_gauss['time_ms'], 'o-', label='Гаусс', linewidth=2, markersize=6)
ax1.plot(df_seidel['size'], df_seidel['time_ms'], 's-', label='Гаусс-Зейдель', linewidth=2, markersize=6)
ax1.plot(df_yakobi['size'], df_yakobi['time_ms'], '^-', label='Якоби', linewidth=2, markersize=6)
ax1.set_xlabel('Размер матрицы', fontsize=12)
ax1.set_ylabel('Время выполнения (мс)', fontsize=12)
ax1.set_title('Сравнение методов решения СЛАУ\n(линейная шкала)', fontsize=14)
ax1.legend(fontsize=10)
ax1.grid(True, alpha=0.3)

# График 2: Логарифмическая шкала по обеим осям
ax2.loglog(df_gauss['size'], df_gauss['time_ms'], 'o-', label='Гаусс', linewidth=2, markersize=6)
ax2.loglog(df_seidel['size'], df_seidel['time_ms'], 's-', label='Гаусс-Зейдель', linewidth=2, markersize=6)
ax2.loglog(df_yakobi['size'], df_yakobi['time_ms'], '^-', label='Якоби', linewidth=2, markersize=6)
ax2.set_xlabel('Размер матрицы', fontsize=12)
ax2.set_ylabel('Время выполнения (мс)', fontsize=12)
ax2.set_title('Сравнение методов решения СЛАУ\n(логарифмическая шкала)', fontsize=14)
ax2.legend(fontsize=10)
ax2.grid(True, alpha=0.3)

# Добавляем теоретические линии сложности для справки
sizes = np.array(df_gauss['size'])
n3 = sizes**3
n2 = sizes**2

# Масштабируем теоретические кривые к данным
scale_gauss = df_gauss['time_ms'].iloc[-1] / n3[-1]
scale_iterative = df_seidel['time_ms'].iloc[-1] / n2[-1]

ax2.loglog(sizes, scale_gauss * n3, 'k--', alpha=0.5, label='O(n³)')
ax2.loglog(sizes, scale_iterative * n2, 'k:', alpha=0.5, label='O(n²)')
ax2.legend(fontsize=10)

plt.tight_layout()

# Сохраняем оба графика
plt.savefig('time_comparison_combined.png', dpi=300, bbox_inches='tight')

plt.show()
plt.close()



# Отдельно сохраняем график с логарифмической шкалой
plt.figure(figsize=(10, 6))
plt.loglog(df_gauss['size'], df_gauss['time_ms'], 'o-', label='Гаусс', linewidth=2, markersize=8)
plt.loglog(df_seidel['size'], df_seidel['time_ms'], 's-', label='Гаусс-Зейдель', linewidth=2, markersize=8)
plt.loglog(df_yakobi['size'], df_yakobi['time_ms'], '^-', label='Якоби', linewidth=2, markersize=8)

# Теоретические линии сложности
plt.loglog(sizes, scale_gauss * n3, 'k--', alpha=0.7, linewidth=1, label='O(n³)')
plt.loglog(sizes, scale_iterative * n2, 'k:', alpha=0.7, linewidth=1, label='O(n²)')

plt.xlabel('Размер матрицы', fontsize=14)
plt.ylabel('Время выполнения (мс)', fontsize=14)
plt.title('Сравнение методов решения СЛАУ\n(логарифмическая шкала по обеим осям)', fontsize=16)
plt.legend(fontsize=12)
plt.grid(True, alpha=0.3)

plt.savefig('time_comparison_log_log.png', dpi=300, bbox_inches='tight')

plt.show()
plt.close()



# Дополнительный анализ: вычисление коэффициентов роста

for i in range(1, len(df_gauss)):
    size_prev = df_gauss['size'].iloc[i-1]
    size_curr = df_gauss['size'].iloc[i]
    
    time_gauss_prev = df_gauss['time_ms'].iloc[i-1]
    time_gauss_curr = df_gauss['time_ms'].iloc[i]
    
    time_seidel_prev = df_seidel['time_ms'].iloc[i-1]
    time_seidel_curr = df_seidel['time_ms'].iloc[i]
    
    time_yakobi_prev = df_yakobi['time_ms'].iloc[i-1]
    time_yakobi_curr = df_yakobi['time_ms'].iloc[i]
    
    # Коэффициент увеличения размера
    size_ratio = size_curr / size_prev
    
    # Коэффициенты увеличения времени
    gauss_ratio = time_gauss_curr / time_gauss_prev
    seidel_ratio = time_seidel_curr / time_seidel_prev
    yakobi_ratio = time_yakobi_curr / time_yakobi_prev
    
