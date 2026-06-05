# Сетка и граничные условия — практическое руководство

Документ для пользователя. Описывает, как загрузить сетку из `.msh`, задать граничные условия в JSON и связать всё это с солвером. Архитектурные детали — в `boundary_conditions.md`.

---

## 1. Пайплайн

```
   Gmsh (.geo, .msh)         JSON (config)
          │                        │
          ▼                        ▼
    readGmshMesh         parseBoundarySpecFromFile
          │                        │
          ▼                        ▼
        Mesh ───────► compileBoundarySpec ─────► BoundaryConditions
                                                       │
                                                       ▼
                                                 ExplicitCDSolver
```

Каркас типичного main:

```cpp
auto material = std::make_shared<NeoHookean>(mu, k, rho);
Mesh mesh = readGmshMesh("meshes/cook_membrane_2d.msh",
    ProblemType::PlaneStrain, material, /*kHg=*/0.01*mu);

BoundarySpec spec = parseBoundarySpecFromFile("config/cook.json");
BoundaryConditions bcs = compileBoundarySpec(spec, mesh);

TimeStepping ts{ /*dt*/ 1e-6, /*tEnd*/ 0.01, /*outputEvery*/ 50 };
SerialAssembler assembler;
ExplicitCDSolver solver(mesh, assembler, bcs, ts);
solver.run();
```

Ключевые свойства:

- **JSON парсится без сетки**. Группы — это имена; резолв в номера нод происходит на шаге `compileBoundarySpec(spec, mesh)`. Можно собирать BC и сетку независимо.
- **`spec` должен жить столько же, сколько солвер**: `BoundaryConditions` держит сырые указатели на амплитудные кривые, которыми владеет `BoundarySpec`.

---

## 2. Что даёт `readGmshMesh`

Принимает Gmsh ASCII v4.x. Поддерживаемые элементы:

| Размерность сетки | Объём | Граница |
|---|---|---|
| 2D | Quad4 (Gmsh type 3) | Line2 (type 1) |
| 3D | Hex8 (type 5) | Quad4 (type 3) |

Размерность определяется автоматически: есть Hex8 → 3D, иначе 2D. Прочие типы элементов вызовут исключение.

Каждая Gmsh `Physical` группа становится:

- **node set** с тем же именем (уникальные ноды всех элементов группы);
- **facet set**, если группа сидит на границе (`dim = meshDim − 1`). Для каждого граничного элемента ридер находит родительский Quad4/Hex8 и индекс локальной грани.

Параметры:

| Параметр | Назначение |
|---|---|
| `path` | путь к `.msh` |
| `problemType` | `PlaneStrain` / `PlaneStress` / `Axisymmetric` для Quad4; в 3D игнорируется |
| `material` | общий `MaterialModel` для всех Гаусс-точек |
| `hourglassStiffness` | пенальти Ganzenmüller для редуцированной интеграции (Pa); 0 = выключено |
| `useReducedIntegration` | `true` (по умолч.) → 1 точка + hourglass; `false` → 2×2 / 2×2×2 без стабилизации |

Размер `.msh` ≤ десятков тысяч элементов читается мгновенно. Узкое место — поиск родителя для каждого граничного элемента (O(N log N)).

---

## 3. Какие BC доступны и как они задаются

### 3.1. Dirichlet — кинематическое предписание перемещений

Закрепляет выбранные компоненты `u` на нодах группы. Значение во времени:

```
u_d(t) = baseValue_d * amplitude(t)        для каждого зафиксированного компонента d
```

Если `baseValue = 0` и амплитуды нет — это «жёсткая фиксация»: `u = v = a = 0` каждый шаг (быстрая ветка `BoundaryConditions::fixedDofs`). Иначе компонент попадает в `prescribedDisp` с лямбдой, считающей `base · amp(t)`.

Ограничения:
- `u`, `v`, `a` для зафиксированного DOF полностью контролируются солвером (внутренние и внешние силы на этом DOF игнорируются).
- В 2D-сетке нельзя фиксировать компонент `z`.

### 3.2. Pressure (давление) — *запланировано на Iter 3*

Скалярное давление на facet set. Положительное значение давит **внутрь** тела. Направление — деформированная нормаль фасета (follower load).

Сейчас `compileBoundarySpec` бросает `std::runtime_error`, если в спеке встречается `PressureBc`, — это намеренный страж, чтобы не было «тихого» пропуска нагрузки до того, как ассемблер научится её собирать.

### 3.3. NodalForce (сосредоточенная сила) — *запланировано на Iter 3*

Сила, добавляемая к вектору внешних сил на каждой ноде группы. Та же временная модель: `F_d(t) = baseValue_d · amplitude(t)`. На текущий момент тоже отбраковывается компилятором BC.

### 3.4. Амплитудные кривые

Скалярные функции времени, на которые умножается `baseValue`. Реализации:

| Тип | Параметры | Поведение |
|---|---|---|
| `constant` | `value` | константа |
| `ramp` | `t0, t1, v0, v1` | `v0` при `t≤t0`, линейная интерполяция, `v1` при `t≥t1` |
| `table` | `points: [[t,v], …]` | кусочно-линейная таблица; вне диапазона — крайние значения |
| `sine` | `omega, phase, amp` | `amp · sin(ω·t + phase)` |

Пустое имя амплитуды у BC = неявная константа `1.0` (т.е. `value(t) = baseValue`).

---

## 4. JSON — назначение полей

Полная схема:

```jsonc
{
  "amplitudes": {                    // optional — словарь именованных кривых
    "<name>": { "type": "<...>", ... }
  },
  "boundary": [                      // required — массив условий
    { "kind": "dirichlet" | "pressure" | "nodalForce",
      "group":     "<name>",
      "fix":       ["x","y","z"],    // только для dirichlet
      "value":     <scalar | 3-vector>,
      "amplitude": "<name>"          // optional
    }
  ]
}
```

### Поля верхнего уровня

- **`amplitudes`** *(object, optional)* — словарь «имя → описание кривой». Имя из этого словаря потом подставляется в `amplitude` у конкретных BC.
- **`boundary`** *(array, required)* — список граничных условий. Порядок не важен.

### Поля внутри `amplitudes[name]`

- **`type`** — один из `"constant" | "ramp" | "table" | "sine"` — выбирает реализацию.
- **`value`** — для `constant`.
- **`t0, t1, v0, v1`** — для `ramp`.
- **`points`** — для `table`, массив `[t, v]` пар, упорядоченный по `t`.
- **`omega, phase, amp`** — для `sine`.

### Поля внутри элемента `boundary`

- **`kind`** — тип BC: `"dirichlet"`, `"pressure"`, `"nodalForce"`.
- **`group`** — имя `Physical Group` из `.msh` (или зарегистрированного через `mesh.addNodeSet/addFacetSet`). Резолвится позже.
- **`fix`** *(только Dirichlet)* — массив строк из `{"x","y","z"}`, какие компоненты предписаны. Пример: `["x","y"]` — закрепить плоскость, `["x"]` — только горизонталь.
- **`value`**:
  - **Dirichlet**: либо скаляр (бродкастится по всем компонентам из `fix`), либо 3-вектор `[ux,uy,uz]` (компоненты не из `fix` игнорируются). Может отсутствовать → нулевой вектор.
  - **Pressure**: обязательный скаляр (Pa). Положительный = сжатие.
  - **NodalForce**: обязательный 3-вектор `[Fx,Fy,Fz]` (Н).
- **`amplitude`** *(optional)* — имя из `amplitudes`. Пропуск = константа `1.0`.

Любое нарушение схемы → `std::invalid_argument` с сообщением вида `"BoundarySpec JSON: …"`.

---

## 5. Минимальный пример

`.geo` (см. `meshes/cook_membrane_2d.geo`):

```
Physical Curve("fixed",   10) = {4};   // x = 0, защемление
Physical Curve("loaded",  11) = {2};   // x = 48, давление/сила
Physical Surface("body", 100) = {1};
```

Конфиг для одноосного нагружения с линейным разгоном за 1 мс:

```json
{
  "amplitudes": {
    "ramp1ms": { "type": "ramp", "t0": 0, "t1": 1e-3, "v0": 0, "v1": 1 }
  },
  "boundary": [
    { "kind": "dirichlet", "group": "fixed",  "fix": ["x", "y"] },
    { "kind": "dirichlet", "group": "loaded", "fix": ["x"],
      "value": 1.0, "amplitude": "ramp1ms" }
  ]
}
```

Что произойдёт:

1. Все ноды на `fixed` (x = 0) защемляются по обоим компонентам — попадают в `fixedDofs`.
2. Все ноды на `loaded` (x = 48) получают `u_x(t) = 1.0 · ramp1ms(t)`, т.е. на t = 1 мс x-перемещение = 1 единица.
3. Остальные DOF свободны.

---

## 6. Диагностика частых ошибок

| Симптом | Причина |
|---|---|
| `unknown node set 'X'` при `compileBoundarySpec` | имя группы в JSON не совпадает с `Physical` именем в `.msh` |
| `PressureBc not implemented in the explicit solver yet` | напоролись на нереализованную ветку — Iter 2 не умеет давление; уберите запись или дождитесь Iter 3 |
| `unsupported Gmsh element type N` | в `.msh` есть треугольники / тетры / квадратичные элементы; пересохраните Quad4/Hex8 (`Recombine Surface`, `Mesh.SecondOrderIncomplete=0`) |
| `boundary element ... is not adjacent to any volume element` | граничные элементы оказались «висящими»; проверьте, что `Physical Curve/Surface` действительно лежит на границе тела |
| `parametric coordinates in $Nodes are not supported` | `.msh` сохранён с `Mesh.SaveParametric = 1`; пересохраните без этой опции |
