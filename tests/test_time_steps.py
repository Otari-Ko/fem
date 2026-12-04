"""Verify the planned and executed number of fixed steps through fem_run."""

import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from xml.etree import ElementTree as ET


def main(solver, example):
    case = json.loads(example.read_text())
    case["mesh"]["path"] = str(example.parent / case["mesh"]["path"])
    case["output"].update(directory=".", every_n_steps=1)
    for dt, end, steps in (
        (1e-6, 1e-5, 10), (1e-6, 1.05e-5, 11), (1e-6, 2e-7, 1),
        (0.0625, 0.625, 10),
        (0.0625, (10 + 2.0**-48) * 0.0625, 11),  # Two ULPs above ten.
        (1e-300, 1e100, None),
    ):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            case["time"].update(dt=dt, t_end=end)
            spec = directory / "case.json"
            spec.write_text(json.dumps(case))
            run = subprocess.run([solver, spec], cwd=directory, text=True, capture_output=True)
            if steps is None:
                assert run.returncode != 0 and "step count" in run.stderr, run.stderr
                continue
            assert run.returncode == 0, run.stderr
            assert re.search(fr"\bsteps={steps}\b", run.stdout), run.stdout
            frames = ET.parse(directory / "cell.pvd").findall(".//DataSet")
            assert len(frames) == steps + 1, (dt, end, len(frames))
            for step, frame in enumerate(frames):
                assert frame.get("file") == f"cell_{step:06}.vtu"
                assert math.isclose(float(frame.attrib["timestep"]), step * dt)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
