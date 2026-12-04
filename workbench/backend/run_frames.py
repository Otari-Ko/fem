"""Discover snapshots that the solver has finished writing."""

from collections.abc import Iterator
import os
from pathlib import Path
import re


def saved_frames(directory: Path, stem: str, *, newest_first: bool = False) -> Iterator[tuple[int, Path]]:
    filename = re.compile(re.escape(stem) + r'_(\d{6,})\.vtu')
    candidates = [(int(match[1]), entry) for entry in directory.iterdir() if (match := filename.fullmatch(entry.name))]
    for step, path in sorted(candidates, reverse=newest_first):
        try:
            path = path.resolve()
            if not path.is_relative_to(directory) or not path.is_file():
                continue
            with path.open('rb') as stream:
                # The writer opens the final filename before the frame is complete.
                stream.seek(max(0, os.fstat(stream.fileno()).st_size - 128))
                complete = stream.read(128).rstrip().endswith(b'</VTKFile>')
        except OSError:
            continue
        if complete:
            yield step, path
