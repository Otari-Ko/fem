#!/bin/sh
set -eu

project=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
plugin_dir=${FEM_PARAVIEW_PLUGIN_DIR:-"$project/build/paraview-workbench/lib/FemWorkbench"}
if [ ! -f "$plugin_dir/FemWorkbench.so" ]; then
    printf 'Плагин FEM не найден в %s. Соберите его по docs/fem_workbench.md.\n' "$plugin_dir" >&2
    exit 1
fi

exec paraview --plugin-search-paths "$plugin_dir" --plugins FemWorkbench "$@"
