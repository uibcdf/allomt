# LandscapeMT import unblock proposal

Owner: MolI/landscapemt#7; consumer: MolI/allomt#88 and #94.
Source inspected: `3807806f00b53fb2769acdbf1f404b8888c08d15`, clean local tree.
This is a proposal for the provider, not a provider fork or executed receiving.

The unchanged public import `from landscapemt.equilibrium import basin_populations`
still fails on CPython 3.14.10: package initialization eagerly imports BenchLab;
`benchlab/langevin.py:14` imports the unavailable `landscapemt._rust` extension.
Equilibrium and diagnostics contain no direct `_rust` or BenchLab dependency.
The potential validator's BenchLab import is inside its function.

One concrete provider option is to defer only the package-level BenchLab export:

```diff
--- a/landscapemt/__init__.py
+++ b/landscapemt/__init__.py
@@
-from . import benchlab, diagnostics, equilibrium
+from . import diagnostics, equilibrium
+
+
+def __getattr__(name):
+    if name != "benchlab":
+        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
+    from importlib import import_module
+
+    module = import_module(".benchlab", __name__)
+    globals()[name] = module
+    return module
```

Keep `benchlab` in `__all__`; explicit BenchLab use still requires its qualified
native extension. The provider may prefer a different lazy-export design or
qualification of the native artifact. Dependency metadata and official profiles
remain provider decisions; this proposal does not waive a supported-profile gate.

Provider acceptance tests should cover a fresh process where `_rust` is absent:
equilibrium/diagnostics import without importing `landscapemt.benchlab`; the
three AlloMT receiving cases execute unchanged; explicit BenchLab access reports
the provider's dependency diagnostic. A qualified native process must additionally
preserve the current BenchLab public exports and functional smoke test.

The consumer command remains `python examples/check_landscape_linkage_handoff.py`.
It checks complete support (3/8, 3/8, 1/4), an unvisited declared basin
(1/2, 1/2, 0), and 1/8 unassigned mass, with original frame identifiers. Actual
provider execution is still pending. No native build or temporary patched import
was used to claim acceptance. Review when the provider resolves #7 or publishes a
qualified artifact; owner for the retained consumer receipt: AlloMT maintainers.
