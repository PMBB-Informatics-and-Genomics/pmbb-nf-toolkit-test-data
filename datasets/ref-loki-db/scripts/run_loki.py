"""Run an unmodified Biofilter 2.4.3 script (loki-build.py / biofilter.py) on Python >= 3.11.

usage: python3 -I run_loki.py <biofilter_src_dir> <script.py> [script args...]

Two shims, no changes to the Biofilter source:
  - loki/loki_source.py does `import wget` at module level, but wget is only used to download;
    builds here are offline (--cache-only), so a stub module is installed.
  - the entrez loader opens gene2unigene with mode 'rU'; the 'U' flag was removed in Python 3.11
    (it was a no-op since 3.0), so it is stripped from open() modes.
"""
import builtins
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
runpy.run_path(script, run_name="__main__")
