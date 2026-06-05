import numpy as np
import matplotlib.pyplot as plt

# Исходные данные: [время (с), давление (МПа)]
data_mpa =  [
           [0.00, 0.0],

            [0.85, 0.0293309],
            [1.35, 0.0199984],

            [1.85, 0.0293309],
            [2.35, 0.0199984],

            [2.85, 0.0293309],
            [3.35, 0.0199984],

            [3.85, 0.0293309],
            [4.35, 0.0199984],

            [4.85, 0.0293309],
            [5.35, 0.0199984],

            [5.85, 0.0293309],
            [6.35, 0.0199984],

            [6.85, 0.0293309],
            [7.35, 0.0199984],

            [7.85, 0.0293309],
            [8.35, 0.0199984],

            [8.85, 0.0293309],
            [9.35, 0.0199984],

            [9.85, 0.0293309],
            [10.35, 0.0199984]
]

# Коэффициент перевода МПа → мм рт. ст. (1 МПа ≈ 7500.6 мм рт. ст.)
MPA_TO_MMHG = 7500.6

# Преобразуем в мм рт. ст.
time = [p[0] for p in data_mpa]
pressure_mmhg = [p[1] * MPA_TO_MMHG for p in data_mpa]

# Создаём плотную временную сетку для плавной линейной интерполяции
time_dense = np.linspace(min(time), max(time), 500)
pressure_dense = np.interp(time_dense, time, pressure_mmhg)

# Построение графика
plt.figure(figsize=(12, 6))
plt.plot(time_dense, pressure_dense, 'b-', linewidth=2, label='Давление (линейная интерполяция)')
plt.scatter(time, pressure_mmhg, color='red', zorder=5, label='Исходные точки')

# Оформление
plt.xlabel('Время, с', fontsize=12)
plt.ylabel('Давление, мм рт. ст.', fontsize=12)
plt.title('Модель давления в брюшной аорте с аневризмой', fontsize=14)
plt.grid(True, linestyle='--', alpha=0.7)
plt.legend()

# Дополнительно отметим уровни систолы и диастолы
sys_level = 220
dia_level = 150
plt.axhline(y=sys_level, color='r', linestyle=':', alpha=0.5, label='Систола (220 мм рт. ст.)')
plt.axhline(y=dia_level, color='g', linestyle=':', alpha=0.5, label='Диастола (150 мм рт. ст.)')

# Текстовые аннотации
plt.text(0.2, sys_level + 5, '170 мм рт. ст.', color='red', fontsize=9)
plt.text(0.2, dia_level + 5, '100 мм рт. ст.', color='green', fontsize=9)

plt.tight_layout()
plt.show()

# Вывод информации о нефизиологичности начального нуля (предупреждение)
if pressure_mmhg[0] < 1:
    print("⚠️ ВНИМАНИЕ: начальное давление равно 0 мм рт. ст. – это нефизиологично для аорты.")
    print("   Рекомендуется заменить первую точку на [0.0, 0.0199984] (150 мм рт. ст.).")