#!/usr/bin/env python3
"""Regenerate fixtures, exercise both CLIs and run generated meshes in fem."""

import csv
import importlib.util
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True


def run(*args, cwd, success=True):
    result = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    assert (result.returncode == 0) == success, (args, result.stdout, result.stderr)
    return result.stdout


def main():
    root, fem_run, checker, work = map(lambda p: Path(p).resolve(), sys.argv[1:])
    work.mkdir(parents=True, exist_ok=True)
    gen = root / "tools/gen_polycrystal.py"
    converter = root / "tools/kolobenko_to_bunge.py"
    with tempfile.TemporaryDirectory(prefix="polycrystal tools-", dir=work) as tmp:
        scratch = Path(tmp)
        for dim in (2, 3):
            stem = scratch / f"generated_{dim}d"
            args = [sys.executable, str(gen), "--dim", str(dim), "--size", "2", "1.5"]
            if dim == 3:
                args += ["1"]
            args += ["--cells", "4", "3"] + (["2"] if dim == 3 else [])
            args += ["--grains", "4", "--seed", "17", "--out", str(stem)]
            run(*args, cwd=scratch)
            for suffix in (".msh", "_grains.csv"):
                expected = (root / f"tests/fixtures/generated_{dim}d{suffix}").read_bytes()
                assert Path(str(stem) + suffix).read_bytes() == expected
            # A fresh process and a different output path must preserve bytes.
            run(*args[:-1], str(scratch / "repeat"), cwd=scratch)
            for suffix in (".msh", "_grains.csv"):
                assert (scratch / ("repeat" + suffix)).read_bytes() == Path(str(stem) + suffix).read_bytes()
            run(*args, "--seed", "18", "--out", str(scratch / "changed"), cwd=scratch)
            assert (scratch / "changed_grains.csv").read_bytes() != Path(str(stem) + "_grains.csv").read_bytes()
        run(str(checker), str(root), str(scratch), cwd=scratch)

        output = run(sys.executable, str(gen), "--dim", "2", "--size", "1", "1",
                     "--cells", "1", "1", "--grains", "64", "--seed", "17",
                     "--out", str(scratch / "empty"), cwd=scratch)
        assert "1/64 nonempty grains" in output
        with (scratch / "empty_grains.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 1
        physical = (scratch / "empty.msh").read_text().split("$PhysicalNames\n")[1].split("$EndPhysicalNames")[0]
        assert len(re.findall(r'2 \d+ "grain_\d+"', physical)) == 1
        assert rows[0]["group"] in physical

        for dim, name, count in ((2, "generated_2d", 12), (3, "generated_3d", 24), (2, "empty", 1)):
            cfg = json.loads((root / "examples/crystal_plasticity_single/shear.json").read_text())
            cfg["mesh"].update(path=str(scratch / (name + ".msh")),
                               problem_type="plane_strain" if dim == 2 else "three_dimensional")
            body = cfg["materials"]["body"]
            body["groups"] = ["grain_*"]
            body["orientation"] = {"type": "euler_bunge", "file": name + "_grains.csv"}
            axes = list("xyz"[:dim])
            cfg["boundary_conditions"] = {"boundary": [
                {"kind": "dirichlet", "group": "ymin", "fix": axes, "value": 0},
                {"kind": "dirichlet", "group": "ymax", "fix": axes[1:], "value": 0},
                {"kind": "dirichlet", "group": "ymax", "fix": ["x"], "value": 0.001}]}
            cfg["time"] = {"dt": 1e-10, "t_end": 1e-10}
            cfg["output"].update(directory=str(scratch / (name + "_vtk")), stem="grains",
                                 every_n_steps=1, fields=["region_id", "cauchy_stress", "mean_odqvist"])
            path = scratch / (name + ".json")
            path.write_text(json.dumps(cfg))
            run(str(fem_run), str(path), cwd=scratch)
            vtk = ET.parse(scratch / (name + "_vtk") / "grains_000001.vtu")
            ids = list(map(float, vtk.find('.//CellData/DataArray[@Name="region_id"]').text.split()))
            assert len(ids) == count and set(ids) == set(range(1 if name == "empty" else 4))
            for array in vtk.findall(".//DataArray"):
                assert all(math.isfinite(float(v)) for v in array.text.split())

        for i, invalid in enumerate((
                ["--size", "1"], ["--size", "0", "1"], ["--size", "nan", "1"],
                ["--size", "inf", "1"], ["--size", "1e308", "1e308"],
                ["--size", "5e-324", "1"],
                ["--cells", "0", "1"], ["--cells", "1"], ["--grains", "0"], ["--dim", "4"],
                ["--rotate-z90"])):
            stem = scratch / f"invalid_{i}"
            run(sys.executable, str(gen), "--dim", "2", "--size", "1", "1", "--cells", "1", "1",
                "--grains", "1", "--seed", "17", "--out", str(stem), *invalid, cwd=scratch, success=False)
            assert not Path(str(stem) + ".msh").exists()

        converted = scratch / "converted.csv"
        run(sys.executable, str(converter), "--out", str(converted), cwd=scratch)
        assert converted.read_bytes() == (root / "examples/polycrystal_shear_2d/kolobenko_grains_bunge.csv").read_bytes()
        spec = importlib.util.spec_from_file_location("kolobenko", converter)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        source = (root / "experiments/crystal_plasticity_reference/Compute_PK2_field_crystal_plasticity.f90").read_text()
        for i in (1, 2, 3):
            values = re.search(rf"angle{i}\s*=\s*\[([^\]]+)\]", source).group(1)
            assert tuple(float(v.lower().replace("d", "e")) for v in values.split(",")) == getattr(module, f"ANGLE{i}")
        for angles in ((0, 0, 0), (0.4, 0, 1.2), (0.4, math.pi, 1.2), (0, math.pi/2, 0)):
            Q = module.bunge_orientation(*angles)
            restored = module.bunge_orientation(*module.to_bunge(Q))
            assert max(abs(Q[i][j] - restored[i][j]) for i in range(3) for j in range(3)) < 1e-12
    print("PASS: reproducible meshes, exterior groups, fem_run, empty grains, CLI errors and 163 converted orientations")


if __name__ == "__main__":
    main()
