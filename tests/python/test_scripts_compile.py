"""Every Python file of the tests and CI must at least be valid Python."""

import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]


def python_files():
    return sorted(p for folder in ("tests", "ci") for p in (ROOT / folder).rglob("*.py"))


@pytest.mark.parametrize("path", python_files(), ids=lambda p: str(p.relative_to(ROOT)))
def test_compiles(path):
    compile(path.read_text(encoding="utf-8"), str(path), "exec")
