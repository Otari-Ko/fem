#!/usr/bin/env python3
"""Generate independent 3D inputs and run the C++ property checks."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    root, checker, build = map(Path, sys.argv[1:])
    with tempfile.TemporaryDirectory(prefix="polycrystal_3d-", dir=build) as tmp:
        scratch = Path(tmp)
        args = [sys.executable, str(root / "tools/gen_polycrystal.py"), "--dim", "3",
                "--size", "1", "1.25", "0.8", "--cells", "10", "10", "10",
                "--grains", "8", "--seed", "17"]
        template = json.loads((root / "examples/crystal_plasticity_single/shear.json").read_text())
        template["mesh"]["density"] = 27.0
        configs = []
        for name in ("base", "rotated", "repeat"):
            options = ["--rotate-z90"] if name == "rotated" else []
            subprocess.run([*args, "--out", str(scratch / name), *options], check=True)
            template["mesh"]["path"] = name + ".msh"
            template["materials"]["body"]["orientation"] = {
                "type": "euler_bunge", "file": name + "_grains.csv"}
            config = scratch / (name + ".json")
            config.write_text(json.dumps(template))
            configs.append(config)

        for suffix in (".msh", "_grains.csv"):
            if (scratch / ("base" + suffix)).read_bytes() != (scratch / ("repeat" + suffix)).read_bytes():
                raise RuntimeError("same seed changed the bytes of " + suffix)

        subprocess.run([str(checker), *map(str, configs)], check=True)


if __name__ == "__main__":
    main()
