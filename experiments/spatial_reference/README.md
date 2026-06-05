# Spatial-form reference archive

Это **архив** предыдущей реализации FEM-кода, использовавшей **смешанную
(spatial-over-reference) формулировку**: внутренняя сила считалась через
напряжение Кирхгофа $S$ (наше обозначение, книжное $\tau$) и пространственные
производные функций форм $\partial N/\partial x$, с интегрированием по
отчётному объёму $\Omega_0$.

Формула (Wriggers 4.100, Remark 4.5):

$$f_\text{int}^{Ii} = \int_{\Omega_0} S_{ij} \cdot \frac{\partial N_I}{\partial x_j} \, dV_0$$

## Когда сделан архив

**Дата:** 2026-04-21

**Причина переключения на Lagrangian-форму:**
- Естественный интерфейс с библиотекой MCT, возвращающей Pk2nd и
  $\partial \text{Pk2nd}/\partial E$, без push-forward тангенса.
- Для целевого use case (сложные материалы, 2000+ FLOPs на stress-вызов)
  теоретический выигрыш spatial-формы в производительности (~30–45% на
  простых материалах) сжимается до 2–5% — в пределах шума.
- Концептуальная простота «всё в отчётной конфигурации» без смешанных
  координатных систем.

Подробный контекст обсуждения и trade-off'ов зафиксирован в
`memory/project_formulation_benchmark_plan.md`.

## Что в архиве

| Файл | Соответствие в активном коде |
|---|---|
| `material_model.h` | `src/material/material_model.h` (интерфейс `computeStressPk1st`) |
| `neo_hookean.h` | `src/material/neo_hookean.h` (объявление Pk1st-варианта) |
| `neo_hookean.cpp` | `src/material/neo_hookean.cpp` (возвращает `F * Pk2nd`) |
| `quad4.cpp` | `src/element/quad4.cpp` (spatial-форма с $B_0$ и $S$ Кирхгофа) |
| `hex8.cpp` | `src/element/hex8.cpp` (spatial-форма в 3D) |

Не включены — не менялись при переключении:
- `element.h/.cpp` (базовый класс)
- `quad4.h`, `hex8.h` (публичные интерфейсы элементов)
- `material_state.h`
- `quadrature/*`, `io/*`, `solver/*`, `mesh/*`, `assembler/*`

## Как использовать

Архив **не собирается и не используется в активной сборке**. Не добавляется
в `CMakeLists.txt`. Это эталонная реализация для:

1. **Будущего бенчмарка** (`project_formulation_benchmark_plan.md`) —
   сравнения производительности spatial vs Lagrangian на разных сложностях
   материала. После Iter 3, когда появится MCT для эмуляции реалистичной
   стоимости стресса, эти файлы станут основой «spatial»-ветки бенчмарка.

2. **Потенциального отката.** Если бенчмарк покажет, что на реальных задачах
   spatial-форма даёт значимый выигрыш (>10%), эти файлы — готовая точка
   возврата. Нужно будет только обратно поменять `MaterialModel::computeStressPk2nd`
   на `computeStressPk1st` и подменить `quad4.cpp`/`hex8.cpp`.

3. **Документирования истории решений.** Если в будущем встанет вопрос
   «почему мы не сделали spatial-форму?», ответ: «делали, потом осознанно
   переключились — вот код и вот обоснование».

## Ключевые отличия от Lagrangian-формы

### В `MaterialModel` (интерфейс)

**Spatial (архив):**
```cpp
virtual Matrix3d computeStressPk1st(const Matrix3d& F, MaterialState& state) const = 0;
```

**Lagrangian (активный):**
```cpp
virtual Matrix3d computeStressPk2nd(const Matrix3d& F, MaterialState& state) const = 0;
```

### В `Quad4::computeInternalForce` / `Hex8::computeInternalForce`

**Spatial (архив):**
- Считает `dN/dx = dN/dxi · jeCur^{-1}` (пространственные градиенты).
- Получает `Pk1st` от материала.
- Делает push-forward: `S_Kirchhoff = Pk1st · F^T`.
- Строит **разреженную** `B_0` (в основном копирование из `dN/dx`).
- `f_int += B_0^T · S_voigt · detJeRef · w`.

**Lagrangian (активный):**
- Считает `dN/dX = dN/dxi · JeRefInv` (отчётные градиенты).
- Получает `Pk2nd` от материала.
- Никакого push-forward.
- Строит **плотную** `B_L` (содержит произведения $F_{iI} \cdot \partial N/\partial X_J$).
- `f_int += B_L^T · Pk2nd_voigt · detJeRef · w`.

### В `NeoHookean::computeStress*`

**Spatial (архив):**
```cpp
Matrix3d Pk2nd = mu * (I - Cinv) + 0.5 * lambda * (J*J - 1) * Cinv;
return F * Pk2nd;  // Pk1st
```

**Lagrangian (активный):**
```cpp
Matrix3d Pk2nd = mu * (I - Cinv) + 0.5 * lambda * (J*J - 1) * Cinv;
return Pk2nd;      // без умножения на F
```

## Формулы и ссылки на Wriggers

| Величина | Spatial-форма | Lagrangian-форма | Wriggers |
|---|---|---|---|
| Напряжение в интеграле | $S$ Кирхгофа (книжное $\tau$) | $\text{Pk2nd}$ (книжное $S$) | 3.84 / 3.104 |
| Градиент функции формы | $\partial N/\partial x$ | $\partial N/\partial X$ | 4.10 |
| $B$-матрица | $B_0$ (разреженная) | $B_L$ (плотная) | 4.94 / — |
| Основная формула | $\int B_0^T \cdot S_\text{voigt} \, dV_0$ | $\int B_L^T \cdot \text{Pk2nd}_\text{voigt} \, dV_0$ | 4.100 / 4.97 |
