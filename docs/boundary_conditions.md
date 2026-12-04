# Архитектура BC-системы и JSON-конфига

Слои разделены, чтобы парсинг JSON не зависел от меша, а описание BC — от формата солвера.

```
JSON-файл  →  BoundarySpec  →  BoundaryConditions  →  ExplicitCDSolver
            (bc_json.cpp)     (compile_bcs.cpp)
```

---

## 1. `src/bc/amplitude_curve.{h,cpp}` — временные профили

Базовый интерфейс `AmplitudeCurve` с методом `evaluate(t) → double`. Реализации:

- **`ConstantAmplitude(value)`** — постоянная.
- **`RampAmplitude(t0, t1, v0, v1)`** — кусочно-линейный рамп: `v0` при `t≤t0`, линейная интерполяция между `(t0,v0)` и `(t1,v1)`, `v1` при `t≥t1`.
- **`TableAmplitude(points)`** — кусочно-линейная таблица с binary search через `std::upper_bound`; вне диапазона — удержание крайних значений.
- **`SineAmplitude(omega, phase, amp)`** — `amp · sin(ω·t + phase)`.
- **`OneMinusCosAmplitude(T)`** задаёт периодический безразмерный множитель `1 − cos(2πt/T)`. Конструктор принимает конечный положительный период в единицах времени расчёта. Метод `evaluate(t)` даёт 0 при старте, 1 при T/4, 2 при T/2 и 0 при T. Начальный наклон равен нулю. При длительности расчёта больше T цикл повторяется. Для желаемого пика давления или перемещения базовое значение берут равным половине пика. Так же масштабируется матрица H в периодическом ГУ.
- **`SumAmplitude(terms)`** хранит ссылки на кривые того же `BoundarySpec`. Метод `evaluate(t)` возвращает сумму значений всех слагаемых при одном и том же времени. Результат используется как скалярный множитель ГУ.

Кривые иммутабельны после конструирования и не имеют состояния — безопасны для шарения по нескольким BC.

---

## 2. `src/bc/boundary_spec.{h,cpp}` — высокоуровневое описание BC

Mesh-независимое представление. Группы хранятся как **имена**, не как списки нод — резолв происходит позже, на этапе `compileBoundarySpec`. Это и позволяет читать JSON до того, как меш построен.

```cpp
struct DirichletBc {
    std::string groupName;
    std::array<bool,3> fixed;       // покомпонентный флаг
    Vector3d baseValue;             // value(t) = baseValue * amplitude(t)
    std::string amplitudeName;      // пусто = неявная 1.0
};

struct PressureBc { std::string groupName; double baseValue; std::string amplitudeName; };
struct NodalForceBc { std::string groupName; Vector3d baseValue; std::string amplitudeName; };

struct BoundarySpec {
    std::unordered_map<std::string, std::unique_ptr<AmplitudeCurve>> amplitudes;
    std::vector<DirichletBc> dirichlet;
    std::vector<PressureBc> pressure;
    std::vector<NodalForceBc> nodalForce;
    const AmplitudeCurve* findAmplitude(const std::string& name) const;
};
```

Соглашение: `value(t) = baseValue · amplitude(t)`; пустое `amplitudeName` = константа 1.0; зафиксированный DOF с `baseValue=0` и без амплитуды — это «просто фикс».

`findAmplitude` возвращает `nullptr` для пустого имени и кидает `std::out_of_range` для неизвестного.

---

## 3. `src/io/bc_json.{h,cpp}` — JSON-парсер

Использует `nlohmann::json` (header-only, через FetchContent). Две функции:

```cpp
BoundarySpec parseBoundarySpecFromJsonString(const std::string& jsonText);
BoundarySpec parseBoundarySpecFromFile(const std::string& path);
```

`resolveAmplitude` собирает именованные кривые из объекта `amplitudes`. Обычные кривые разбирает `parseAmplitude`. Для типа `sum` берёт минимум два различных имени из списка `curves`, рекурсивно разрешает ссылки и сохраняет результат в том же `BoundarySpec`. Допустимы вложенные суммы и любой порядок определений. Отсутствующее имя или цикл прерывают чтение постановки.

### Схема

```jsonc
{
  "amplitudes": {                          // optional
    "ramp1": { "type": "ramp", "t0": 0, "t1": 1e-3, "v0": 0, "v1": 1 },
    "tab":   { "type": "table", "points": [[0,0],[1e-3,1]] },
    "sin":   { "type": "sine", "omega": 6.28e3, "phase": 0, "amp": 1 },
    "smooth":{ "type": "one_minus_cos", "T": 0.001 },
    "c":     { "type": "constant", "value": 1.0 }
  },
  "boundary": [                            // required
    { "kind":"dirichlet", "group":"left",  "fix":["x","y"], "value":0 },
    { "kind":"dirichlet", "group":"right", "fix":["x"],     "value":[0.01,0,0], "amplitude":"ramp1" },
    { "kind":"pressure",  "group":"top",   "value":1e6,     "amplitude":"sin" },
    { "kind":"nodalForce","group":"tip",   "value":[0,-1e3,0] }
  ]
}
```

### Особенности

- `fix` принимает любое подмножество `{"x","y","z"}`.
- `value` для `dirichlet` — либо скаляр (бродкастится по флагам `fix`), либо 3-вектор; компоненты не из `fix` игнорируются вниз по конвейеру.
- `value` для `nodalForce` — обязательный 3-вектор.
- Все ошибки схемы — `std::invalid_argument` с осмысленным сообщением (`"BoundarySpec JSON: …"`), включая неизвестный тип амплитуды, неверную форму `value`, неизвестную компоненту в `fix`, отсутствующий `boundary`.
- Имена групп **не резолвятся** на этом слое — хранятся как строки.

---

## 4. `src/bc/compile_bcs.{h,cpp}` — компиляция в формат солвера

```cpp
BoundaryConditions compileBoundarySpec(const BoundarySpec& spec, const Mesh& mesh);
```

Что делает:

1. Если в спеке есть `pressure` или `nodalForce` — кидает `std::runtime_error` (Iter 2 их не поддерживает; Iter 3 подключит follower-pressure).
2. Для каждого `DirichletBc`:
   - резолвит `groupName` через `mesh.nodeSet(name)`;
   - проверяет, что зафиксированные компоненты не выходят за `mesh.dim()` (иначе исключение);
   - для каждой ноды и каждой зафиксированной компоненты вычисляет `dof = dim*nodeId + comp`;
   - **«дешёвая ветка»**: если `baseValue==0` и амплитуды нет → кладёт DOF в `BoundaryConditions::fixedDofs` (солвер просто обнуляет u, v, a);
   - **«дорогая ветка»**: иначе пушит `PrescribedDisp{dof, λ(t)}`, где λ захватывает `base` и указатель на `AmplitudeCurve` и считает `base * amp->evaluate(t)`. Если амплитуды нет — λ возвращает константу `base`.

**Lifetime-контракт:** возвращённые лямбды держат сырые указатели в кривые, которыми владеет `BoundarySpec`. Спека должна жить минимум столько же, сколько солвер.

---

## 5. `src/mesh/mesh.{h,cpp}` — расширение под группы

Добавлено к существующему `Mesh`:

- `struct Facet { int elemId; int localFaceId; }` — для будущего pressure-BC, без копии координат.
- `addNodeSet / nodeSet / hasNodeSet` — `unordered_map<string, vector<int>>`, имена в стиле Gmsh physical groups, перезапись по конфликту.
- `addFacetSet / facetSet / hasFacetSet` — то же для фасетов.
- Доступ только к чтению через `const std::vector<int>&` / `const std::vector<Facet>&`; неизвестное имя — `std::out_of_range`.

Группы **не используются** в кинематике/конститутиве — только BC-компилятором и постпроцессингом.

---

## 6. Тесты

| Файл | Что проверяет | Результат |
|---|---|---|
| `tests/test_amplitude_curve.cpp` | Значения кривых на границах и внутри интервалов, периодичность и плавный старт косинусного закона | PASS |
| `tests/test_bc_json.cpp` | Парсинг полной схемы (амплитуды + dirichlet/pressure/nodalForce), формы `value` (скаляр/вектор), ошибки на bad input | PASS |
| `tests/test_dirichlet_via_spec.cpp` | Сквозной прогон: JSON-строка → `BoundarySpec` → `compileBoundarySpec(mesh)` → `ExplicitCDSolver`. Одноосное растяжение Quad4 с `dirichlet/ramp` против аналитики StVK. | PASS, rel. ошибка `2.015e-16` |

Тесты добавлены в `CMakeLists.txt` (`test_amplitude_curve`, `test_bc_json`, `test_dirichlet_via_spec`).

---

## 7. Сборка

`CMakeLists.txt` подключает `nlohmann/json` в порядке: `find_package(nlohmann_json 3.10 CONFIG QUIET)`, иначе **скачивает headers-only zip** (~700 КБ) релиза `v3.11.3` с GitHub и собирает `INTERFACE` цель `nlohmann_json::nlohmann_json`. Eigen — аналогично, с фолбэком на git-зеркало 3.4.0. `fem_core` линкуется к обоим как `PUBLIC`.

Все новые `.cpp` (`bc/*.cpp`, `io/bc_json.cpp`) добавлены в список источников `fem_core`. На `-j2` собирается чисто, на `-j16` падал по OOM (Eigen + json.hpp шаблоны × 16 параллельных TU > доступной памяти).

---

## Что ещё не сделано (для Iter 3)

- Gmsh-ридер `.msh` (заполнение `nodeSets_`/`facetSets_` из physical groups).
- Сборка follower-pressure нагрузки в ассемблере — узкое место `compileBoundarySpec` сейчас явно бросает на любой `PressureBc`.
- Учёт `NodalForceBc` (нужен внешний вектор сил в `ExplicitCDSolver::step`).
