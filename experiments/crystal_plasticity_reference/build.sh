#!/usr/bin/env bash
# Build the original law separately from fem, validate all scenarios, then
# replace the CSV fixtures. Compiler outputs remain under the ignored build/.
set -euo pipefail

reference_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(cd -- "$reference_dir/../.." && pwd)
build_dir="$repo_dir/build/crystal_plasticity_reference"
fixtures_dir="$repo_dir/tests/fixtures/crystal_plasticity"
scenarios=(shear_identity shear_rot_a shear_rot_b tension_rot_a mixed_rot_b)

mkdir -p "$build_dir/generated"
cd -- "$build_dir"
gfortran -O0 -fno-fast-math -o driver \
    "$reference_dir/euler_module.f90" \
    "$reference_dir/palpha_module.f90" \
    "$reference_dir/one_step_cryastal_pasticity.f90" \
    "$reference_dir/driver.f90"

for scenario in "${scenarios[@]}"; do
    ./driver "$scenario" > "generated/$scenario.csv"
done
mkdir -p "$fixtures_dir"
for scenario in "${scenarios[@]}"; do
    cp -- "generated/$scenario.csv" "$fixtures_dir/$scenario.csv"
done
