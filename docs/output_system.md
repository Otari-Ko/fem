# Система вывода: snapshot-ы, probe-ы, наблюдатели

Документ для тех, кто:

- хочет понять, как FEM-решатель выдаёт данные наружу — в файлы или другие модули;
- собирается добавить новый тип скалярного вывода (например, кинетическую энергию, контактную силу, индикатор повреждения);
- хочет получить временной ряд силы реакции / смещения / любой другой величины, не лазая в код решателя;
- собирается передавать данные из решателя во внешний процесс (Python, ZeroMQ-шину, программу управления экспериментом).

## Идея в одной картинке

```
                ┌─────────────────────────────────────┐
                │       ExplicitCDSolver::run()       │
                │   (предиктор → сборка → корректор)  │
                └──────────────────┬──────────────────┘
                                   │ один раз за шаг
                                   ▼
                ┌─────────────────────────────────────┐
                │              StepContext            │
                │   mesh, fInt, fExt, mDiag, dt       │  ← всё уже посчитано
                └──────────────────┬──────────────────┘
                                   │
                  ┌────────────────┼─────────────────┬─────────────────┐
                  ▼                ▼                 ▼                 ▼
        ┌─────────────────┐ ┌──────────────┐ ┌──────────────┐ ┌──────────────┐
        │ VtkSnapshot     │ │ TimeSeries   │ │ LambdaObs    │ │ YourCustom   │
        │ Observer        │ │ Recorder     │ │ (ad-hoc)     │ │ Observer     │
        │  → .vtu/.pvd    │ │  → .csv      │ │  → in-mem    │ │  → ZMQ /     │
        │                 │ │              │ │              │ │     Python   │
        └─────────────────┘ └──────────────┘ └──────────────┘ └──────────────┘
```

Решатель ничего не знает о форматах вывода. Он только зовёт `onStep(...)` у каждого зарегистрированного наблюдателя один раз за шаг. Все остальное — забота самих наблюдателей.

## Два слоя абстракции

Система делится на два уровня, чтобы не смешивать ортогональные вещи:

### 1. `StepObserver` — «куда и когда писать»

Базовый интерфейс — один виртуальный метод `onStep(step, t, ctx)` и опциональный `finalize()`. Это **низкоуровневая точка расширения**: решатель её вызывает, всё остальное — на стороне наблюдателя. Существующие готовые наблюдатели:

| Класс | Что делает | Куда |
|---|---|---|
| `VtkSnapshotObserver` | Эмитит `.vtu` снапшот с геометрией, полями (Cauchy-stress, vonMises…) и собирает `.pvd` для анимации | файлы |
| `TimeSeriesRecorder` | Сэмплит набор `TimeProbe`-ов и пишет CSV «step, t, …» | файл |
| `LambdaObserver` | Любая lambda — удобно для одноразовых seпплеров в тестах и отладке | в памяти / куда хочешь |

### 2. `TimeProbe` — «что вытащить как одно число»

Это **высокоуровневая абстракция** для скалярных (или коротких векторных) рядов во времени. Параллель с `OutputField` для VTU:

| Что | Для снапшота (`.vtu`) | Для временного ряда (CSV) |
|---|---|---|
| Единица данных | `OutputField` (на каждый элемент) | `TimeProbe` (на каждый шаг) |
| Контейнер / observer | `VtkWriter` / `VtkSnapshotObserver` | `TimeSeriesRecorder` |
| Когда используется | Когда нужны поля по геометрии в отдельные моменты | Когда нужна одна или несколько величин **во времени** |

Готовые probe-ы:
- `ReactionForceProbe` — сумма `fInt - fExt` по набору DOF-ов (сила реакции на Dirichlet-границе).
- `DisplacementProbe` — среднее перемещение по набору DOF-ов.

Расширение тривиально — см. ниже.

## Зависимости (упрощённо)

```
                              ┌───────────────────┐
                              │ ExplicitCDSolver  │
                              └────────┬──────────┘
                                       │ owns observers_
                                       ▼
                             ┌─────────────────────┐
                             │   StepObserver      │  ← интерфейс
                             └─────────────────────┘
                       ┌────────┬────────┴────────┬────────┐
                       │        │                 │        │
              ┌────────▼───┐ ┌──▼──────┐ ┌────────▼─────┐ ┌▼─────┐
              │VtkSnapshot │ │TimeSeri-│ │LambdaObserver│ │User  │
              │Observer    │ │esRecord-│ │              │ │class │
              │  uses      │ │er holds │ │ holds Fn     │ │      │
              │  VtkWriter │ │ probes  │ │              │ │      │
              └────────────┘ └────┬────┘ └──────────────┘ └──────┘
                                  │
                                  ▼
                          ┌───────────────┐
                          │   TimeProbe   │ ← интерфейс
                          └───────┬───────┘
                       ┌──────────┴──────────┐
                       ▼                     ▼
              ┌──────────────────┐  ┌───────────────────┐
              │ReactionForceProbe│  │DisplacementProbe  │
              └──────────────────┘  └───────────────────┘
```

Файлы:

```
src/solver/step_observer.h       ← StepContext + StepObserver + LambdaObserver
src/io/vtk_snapshot_observer.h   ← VtkSnapshotObserver (VTU)
src/io/time_probe.{h,cpp}        ← TimeProbe + готовые probe-ы
src/io/time_series_recorder.{h,cpp}  ← TimeSeriesRecorder (CSV)
```

## Использование

### Через JSON-конфиг (`fem_run`)

В файле `examples/foo.json` к существующим секциям `mesh`, `materials`, `boundary_conditions`, `time`, `output` добавь **опциональную** секцию `probes`:

```json
{
    "mesh":     { ... },
    "materials": { ... },
    "boundary_conditions": { ... },
    "time": {
        "dt": 5e-6,
        "t_end": 5e-3
    },
    "output": {
        "directory": "out",
        "stem": "uniaxial",
        "every_n_steps": 50,
        "fields": ["cauchy_stress", "von_mises"]
    },
    "probes": {
        "csv": "force_displacement.csv",
        "every_n_steps": 1,
        "fields": [
            {
                "type": "reaction",
                "name": "F_right_x",
                "node_set": "right_face",
                "component": 0
            },
            {
                "type": "displacement",
                "name": "u_right_x",
                "node_set": "right_face",
                "component": 0
            }
        ]
    }
}
```

Что произойдёт:
- `fem_run` создаст `out/uniaxial_*.vtu` каждые 50 шагов и `out/uniaxial.pvd` (анимация для ParaView).
- Каждый шаг (`every_n_steps: 1`) допишет строку в `force_displacement.csv`. Колонки: `step, t, F_right_x, u_right_x`. Один такой файл — готовый материал для plot-а F vs u.

Имена `node_set` — это либо имена `Physical Surface` / `Physical Edge` / `Physical Volume` из gmsh-сетки, либо имена, добавленные программно через `Mesh::addNodeSet`. Те же имена, что используются в `boundary_conditions`.

`component`: 0 = x, 1 = y, 2 = z. Probe сложит/усреднит выбранную компоненту по всем узлам набора.

### Из C++-кода (тесты, кастомные сценарии)

```cpp
#include "io/time_probe.h"
#include "io/time_series_recorder.h"
#include "io/vtk_snapshot_observer.h"
#include "solver/explicit_cd.h"
#include "solver/step_observer.h"

ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

// 1. VTU-снапшоты каждые 50 шагов.
{
    VtkWriter w("out", "case");
    w.setCellFields(...);
    solver.addObserver(std::make_shared<VtkSnapshotObserver>(
        std::move(w), /*everyNSteps=*/50));
}

// 2. CSV с force-displacement каждый шаг.
{
    std::vector<int> rightDofs;
    for (int n : mesh.nodeSet("right_face")) rightDofs.push_back(2 * n + 0);

    std::vector<std::unique_ptr<TimeProbe>> probes;
    probes.push_back(std::make_unique<ReactionForceProbe>("F_x", rightDofs));
    probes.push_back(std::make_unique<DisplacementProbe>("u_x", rightDofs));

    solver.addObserver(std::make_shared<TimeSeriesRecorder>(
        std::move(probes), "fd.csv", /*everyNSteps=*/1));
}

// 3. Ad-hoc lambda: своя логика, например подсчёт чего-то для теста.
{
    int peakStep = -1;
    double peakU = 0.0;
    solver.addObserver(std::make_shared<LambdaObserver>(
        [&](int step, double t, const StepContext& ctx) {
            double uMax = ctx.mesh.u().cwiseAbs().maxCoeff();
            if (uMax > peakU) { peakU = uMax; peakStep = step; }
        }));
}

solver.run();   // run() сам зовёт finalize() на всех observer-ах
// CSV и .pvd закрыты; peakStep / peakU видны выше.
```

Все наблюдатели получают одинаковый `StepContext` каждый шаг и могут жить параллельно. Порядок вызова — порядок добавления (`addObserver`), но обычно это не важно — observer-ы независимы.

## Структура `StepContext`

Что получает каждый observer:

```cpp
struct StepContext {
    Mesh& mesh;                  // u(), v(), a(), elements, nodeSets, density
    const VectorXd& fInt;        // ровно та сборка, которую солвер только что сделал
    const VectorXd& fExt;        // ровно тот external force (pressure loads + ...)
    const VectorXd& mDiag;       // диагональная mass matrix (constant за весь run)
    double dt;                   // текущий шаг по времени
};
```

Ключевое — **не надо ничего пересчитывать**. `fInt` и `fExt` — те самые векторы, которые солвер только что использовал для вычисления ускорения. Сила реакции на DOF-е = `fInt(dof) - fExt(dof)`. Никакого второго прогона ассемблера.

`mesh` передаётся по non-const ссылке — потому что некоторые observer-ы (VTK output) вызывают методы, которые мутируют внутренний scratchpad материала (см. [ограничения MCT при параллельной работе](../AGENTS.md#mct-integration)). Это нормально; пиши в `mesh.u()` нельзя — это рвёт инварианты решателя.

## Семантика стрид-а и финализации

- `onStep` вызывается **каждый** шаг, включая step 0 (начальное состояние, сразу после первой сборки `fInt`/`fExt`).
- Каждый observer сам решает, что делать на каждом шаге. Готовые `VtkSnapshotObserver` и `TimeSeriesRecorder` фильтруют по своему `everyNSteps` внутри (step 0 пишут всегда).
- `finalize()` вызывается **один раз** после выхода из `run()` — для каждого observer-а. Тут закрываются файлы, посылаются «end-of-stream» сигналы во внешние процессы и т.п.

## Как добавить новый probe

Допустим, нужен `KineticEnergyProbe(name)` — суммарная кинетическая энергия `½ Σ m_i · v_i²`.

**Шаг 1.** Заголовок `src/io/time_probe.h` — добавь декларацию класса:

```cpp
class KineticEnergyProbe : public TimeProbe {
public:
    explicit KineticEnergyProbe(std::string columnName)
        : name_(std::move(columnName)) {}

    std::string name() const override { return name_; }
    void evaluate(const StepContext& ctx, double* out) const override;

private:
    std::string name_;
};
```

**Шаг 2.** Реализация в `src/io/time_probe.cpp`:

```cpp
void KineticEnergyProbe::evaluate(const StepContext& ctx, double* out) const
{
    const VectorXd& v = ctx.mesh.v();
    const VectorXd& m = ctx.mDiag;
    double T = 0.0;
    for (int64_t i = 0; i < v.size(); ++i) T += 0.5 * m(i) * v(i) * v(i);
    *out = T;
}
```

**Шаг 3.** Если нужно через JSON — добавь ветку в `src/io/json/config.cpp::parseProbes` (валидация `"type": "kinetic_energy"`) и одну ветку в `apps/fem_run.cpp` в цикле построения probe-ов. Если нет — пользуйся напрямую из C++.

**Шаг 4.** Готово. Тест писать желательно, но необязательно — probe stateless и его можно покрыть unit-тестом без solver-а.

Если probe возвращает несколько чисел (например, 3 компоненты вектора), переопредели `numComponents()` и пиши их в `out[0]`, `out[1]`, ... — `TimeSeriesRecorder` сам распакует в колонки `name[0]`, `name[1]`, ...

## Как добавить новый observer

Допустим, нужно **слать каждый шаг JSON-сообщение в Python-процесс** через stdin pipe (или ZeroMQ, или Unix-socket).

```cpp
// src/io/python_pipe_observer.h
#pragma once
#include <cstdio>
#include "solver/step_observer.h"

class PythonPipeObserver : public StepObserver {
public:
    PythonPipeObserver(const std::string& cmd) {
        proc_ = popen(cmd.c_str(), "w");
        if (!proc_) throw std::runtime_error("popen failed");
    }
    ~PythonPipeObserver() override { if (proc_) pclose(proc_); }

    void onStep(int step, double t, const StepContext& ctx) override {
        const double uMax = ctx.mesh.u().cwiseAbs().maxCoeff();
        std::fprintf(proc_, "{\"step\":%d,\"t\":%.17g,\"u_max\":%.17g}\n",
            step, t, uMax);
        std::fflush(proc_);
    }

    void finalize() override {
        if (proc_) { pclose(proc_); proc_ = nullptr; }
    }

private:
    FILE* proc_ = nullptr;
};
```

И запуск:

```cpp
solver.addObserver(std::make_shared<PythonPipeObserver>("python3 my_listener.py"));
solver.run();
```

`my_listener.py` читает JSON-объекты построчно из stdin. Это и есть co-simulation. Аналогично можно сделать ZMQ-publisher, OPC-UA client, gRPC stream — observer держит свой ресурс, FEM ничего об этом не знает.

## Типовые сценарии

### «Хочу F-u curve на одну границу»

В JSON-конфиг — секция `probes` с двумя записями (см. пример выше). После run — открываешь CSV в `pandas` / Excel / gnuplot, plot-ишь `F_right_x` против `u_right_x`. Готово.

### «Хочу VTU + force-displacement одновременно»

Обе секции `output` и `probes` в JSON. Решатель повесит два observer-а сам, они не конфликтуют (`output.every_n_steps` для VTU, `probes.every_n_steps` для CSV — могут быть разные).

### «Хочу мониторить максимальное смещение каждый шаг — пишет ли что-то в файл, или просто хочу пик»

Самое простое — `LambdaObserver` в коде теста:

```cpp
double peakU = 0.0;
solver.addObserver(std::make_shared<LambdaObserver>(
    [&peakU](int, double, const StepContext& ctx) {
        peakU = std::max(peakU, ctx.mesh.u().cwiseAbs().maxCoeff());
    }));
```

Никакого CSV, никаких файлов — просто скаляр в памяти, доступный после `run()`.

### «Хочу передавать reaction force в Python для управления»

Свой observer (см. пример с pipe выше) или ZeroMQ-publisher.

### «Хочу несколько границ и несколько величин в один CSV»

Просто перечисли в `probes.fields` сколько угодно `{type, name, node_set, component}`-записей. Все они окажутся в одних и тех же строках CSV.

### «Хочу разные стрид-ы для разных величин»

Добавь два независимых `TimeSeriesRecorder`-а — каждый со своим списком probe-ов и своим `everyNSteps`. JSON-конфиг сейчас допускает только один блок `probes`, поэтому либо расширь схему (поддержать массив записей с разными CSV/стридами), либо построй второй recorder напрямую в C++.

## Что важно помнить

1. **Observer-ы вызываются каждый шаг**, не каждый K-ый. Стрид — внутри observer-а. Если твой observer тяжёлый — внутри проверь `step % stride == 0`.

2. **`finalize()` зовётся один раз** — гарантия для закрытия ресурсов. Если кинет исключение в onStep, finalize **не** вызовется (как и для остальных observer-ов в этом случае). Поэтому если observer держит критичный ресурс — заверни в RAII (как делают `std::ofstream` и `pclose`).

3. **CSV пишется с точностью `max_digits10`** (17 значащих цифр) — bit-exact round-trip. Не надо беспокоиться о потере точности при сохранении силы реакции, которая обычно — малая разница двух больших чисел.

4. **Step 0 пишется всегда** — даже если стрид > 1. Это нужно, чтобы у CSV была anchor-точка (начальное состояние, обычно u=0, F=0), и чтобы у `.pvd` был кадр на t=0.

5. **`mesh` приходит non-const**, но писать в `mesh.u()/v()/a()` нельзя — этим рвутся инварианты явного CD-решателя. Если хочется менять состояние снаружи (например, для контактного шага) — это уже не observer, это нужно встраивать в сам solver.

6. **Observer не знает про материалы и формулировку** — `StepContext::fInt` уже включает всё (NeoHookean, MCT-материалы, multi-region привязки). Для расчёта силы реакции на Dirichlet-границе формула `fInt - fExt` — универсальная.

## Что НЕ умеет (пока)

- **Probe-ы не имеют доступа к Gauss-point данным.** Если нужно вывести что-то на уровне точек Гаусса (например, повреждение per-GP) — это пишется через `OutputField` (per-element CellData в VTU), не через probe. Probe-ы — для скаляров мешевого уровня.
- **`probes` в JSON принимает только готовые типы `reaction` и `displacement`.** Новый тип — добавь ветку в `parseProbes` + в `fem_run`-цикл (см. «Как добавить новый probe»).
- **Один `probes`-блок на JSON.** Если нужны несколько recorder-ов с разными стридами — пока через C++.
- **Probe возвращает скаляр** (или короткий вектор). Если хочется писать целое поле / тензор в CSV — это другая задача (расширь `numComponents()` или сделай новый recorder).
