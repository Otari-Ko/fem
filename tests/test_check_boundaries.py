"""Verify that the boundary preflight compiles the case without time stepping."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main(solver, example):
    case = json.loads(example.read_text())
    case["mesh"]["path"] = str(example.parent / case["mesh"]["path"])
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        case["output"]["directory"] = str(work / "frames")
        spec = work / "case.json"

        def check():
            spec.write_text(json.dumps(case))
            return subprocess.run([solver, spec, "--check-boundaries"], cwd=work, capture_output=True, text=True)

        valid = check()
        assert valid.returncode == 0 and "periodic node classes" in valid.stdout, valid.stderr
        assert not (work / "frames").exists(), "Preflight created solver output"
        case["boundary_conditions"]["boundary"][0]["H"] = [[0, 0], [0, 0]]
        invalid = check()
        assert invalid.returncode != 0 and "H to match the mesh dimension" in invalid.stderr, invalid.stderr


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
