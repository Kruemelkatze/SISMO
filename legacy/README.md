# Legacy SISMO model versions

This folder holds earlier `.nlogo` versions of the SISMO model, superseded by
the actively developed `model/SISMO.nlogo`.

These are kept as a **frozen historical record, not a runnable snapshot**.
Each one still declares `__includes` / `py:run "from ..."` pointing at
`math_functions.nls`, `setup.nls`, `network-creation.nls`, `a-star.nls`, and
a `lean_code_mp*` Python module — but those shared files were never
version-forked per model release, so the copies now living in `model/` are
the current (`SISMO.nlogo`) versions, not what these older files actually
ran against at the time. Opening one of these directly in NetLogo will
either fail to find its dependencies or, if you supply substitutes, run with
logic these versions were never tested against.

The dependency versions that actually match each of these model releases are
preserved separately in the project's Zenodo archive, not in this git
repository.

## Contents

| File | Notes |
|---|---|
| `SISMO_V8.1_MK.nlogo` | Oldest kept version. Used `intersections_lean_code__legacy.py` (renamed from `lean_code_mp.py` — no `eps` tolerance, off-by-one loop bounds vs. the later `_kw9` rewrite). |
| `SISMO_V9_KW.nlogo` | First version on the `lean_code_mp_kw9` lineage (now `model/intersections_lean_code.py`). |
| `SISMO_V10_FS.nlogo` / `SISMO_V10_FS.nlogox` | Same model, two NetLogo save formats (`.nlogox` is NetLogo's newer XML format). |
| `SISMO_V11_KW.nlogo` | — |
| `intersections_lean_code__legacy.py` | The intersection-calculation module used only by V8.1_MK (renamed from `lean_code_mp.py`). |
| `a-star - Kopie.nls` | A stale pre-refactor save of `a-star.nls`, not referenced by any `.nlogo` file (current or legacy). Diffed against the current `model/a-star.nls`: no logic it holds isn't already present, just older debug prints and an earlier code style. Kept for provenance only. |

See `findings.md` at the repo root for the performance analysis of the
current model (`model/SISMO.nlogo` + `model/intersections_lean_code.py`).
