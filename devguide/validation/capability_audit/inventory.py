"""Recreate the public function inventory for the 2026-12-29 AlloMT audit."""

import ast
import csv
import inspect
import json
import re
import sys
from pathlib import Path

import allomt


def references(path, names):
    """Find direct call sites using the package name or imported operations."""
    tree = ast.parse(path.read_text())
    aliases, modules = {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "allomt":
            for item in node.names:
                if item.name in names:
                    aliases[item.asname or item.name] = item.name
        if isinstance(node, ast.Import):
            for item in node.names:
                if item.name == "allomt":
                    modules.add(item.asname or item.name)
    found = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if isinstance(func, ast.Name) and func.id in aliases:
            found.add(aliases[func.id])
        if (
            isinstance(func, ast.Attribute)
            and isinstance(func.value, ast.Name)
            and func.value.id in modules
            and func.attr in names
        ):
            found.add(func.attr)
    return found


def main():
    """Write CSV to stdout from the repository root and a coverage JSON report."""
    coverage = json.loads(Path(sys.argv[1]).read_text())["files"]
    guide = Path("devguide/CAPABILITIES.md").read_text().splitlines()
    names = sorted(
        name for name in allomt.__all__ if inspect.isfunction(getattr(allomt, name))
    )
    files = sorted(Path("examples").glob("*.py"))
    calls = {f.name: references(f, names) for f in files}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["function", "source", "definition", "catalogue_line", "body_hit", "examples"]
    )
    for name in names:
        function = inspect.unwrap(getattr(allomt, name))
        path = Path(inspect.getfile(function)).relative_to(Path.cwd()).as_posix()
        body = coverage[path]["functions"][function.__name__]
        hit = bool(body["executed_lines"])
        lines = [
            str(i)
            for i, line in enumerate(guide, 1)
            if name in re.findall(r"`(\w+)`", line)
        ]
        examples = [f for f, found in calls.items() if name in found]
        out.writerow(
            [
                name,
                path,
                function.__code__.co_firstlineno,
                " ".join(lines),
                int(hit),
                " ".join(examples),
            ]
        )


if __name__ == "__main__":
    main()
