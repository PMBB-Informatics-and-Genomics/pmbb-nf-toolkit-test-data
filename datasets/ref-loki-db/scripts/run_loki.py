"""Run an unmodified Biofilter 2.4.3 script (loki-build.py / biofilter.py) on Python >= 3.11.

usage: python3 -I run_loki.py <biofilter_src_dir> <script.py> [script args...]
(build.sh runs loki-build.py with PYTHONHASHSEED=0 and -s -P instead of -I; see there)

Four shims, no changes to the Biofilter source:
  - loki/loki_source.py does `import wget` at module level, but wget is only used to download;
    builds here are offline (--cache-only), so a stub module is installed.
  - the entrez loader opens gene2unigene with mode 'rU'; the 'U' flag was removed in Python 3.11
    (it was a no-op since 3.0), so it is stripped from open() modes.
  - loki/loki_db.py ignores the error from "DETACH DATABASE" on a fresh connection by testing
    str(e).startswith('SQLError: no such database: '); newer apsw (3.54 here; 3.44 still has it) drops the
    'SQLError: ' prefix in the message, so the connection is wrapped to restore it.
  - loki/loki_updater.py finds its loader modules with FileFinder.find_module() and
    loader.load_module(), removed in Python 3.12; find_module is re-added on top of find_spec.
"""
import builtins
import importlib.machinery
import importlib.util
import runpy
import sys
import types

src_dir, script = sys.argv[1], sys.argv[2]
sys.argv = [script] + sys.argv[3:]
sys.path.insert(0, src_dir)

if "wget" not in sys.modules:
    stub = types.ModuleType("wget")

    def _no_download(*_a, **_k):
        raise RuntimeError("downloads are disabled in this build (use --cache-only)")

    stub.download = _no_download
    sys.modules["wget"] = stub

_open = builtins.open


def _open_no_u(file, mode="r", *args, **kwargs):
    if isinstance(mode, str) and "U" in mode:
        mode = mode.replace("U", "") or "r"
    return _open(file, mode, *args, **kwargs)


builtins.open = _open_no_u

import apsw  # noqa: E402

_Connection = apsw.Connection
_PREFIX = "SQLError: "


class _Cursor:
    def __init__(self, cur):
        self._cur = cur

    def execute(self, *a, **k):
        try:
            return self._cur.execute(*a, **k)
        except apsw.SQLError as e:
            msg = str(e)
            if msg.startswith("no such database: "):
                raise apsw.SQLError(_PREFIX + msg) from None
            raise

    def __iter__(self):
        return iter(self._cur)

    def __getattr__(self, name):
        return getattr(self._cur, name)


class _ConnectionProxy:
    def __init__(self, *a, **k):
        self._con = _Connection(*a, **k)

    def cursor(self, *a, **k):
        return _Cursor(self._con.cursor(*a, **k))

    def __enter__(self):
        self._con.__enter__()
        return self

    def __exit__(self, *exc):
        return self._con.__exit__(*exc)

    def __getattr__(self, name):
        return getattr(self._con, name)


apsw.Connection = _ConnectionProxy


class _SpecLoader:
    def __init__(self, spec):
        self._spec = spec

    def load_module(self, fullname):
        if fullname in sys.modules:
            return sys.modules[fullname]
        module = importlib.util.module_from_spec(self._spec)
        sys.modules[fullname] = module
        self._spec.loader.exec_module(module)
        return module


def _find_module(self, fullname, path=None):
    spec = self.find_spec(fullname)
    return None if spec is None or spec.loader is None else _SpecLoader(spec)


if not hasattr(importlib.machinery.FileFinder, "find_module"):
    importlib.machinery.FileFinder.find_module = _find_module
runpy.run_path(script, run_name="__main__")
