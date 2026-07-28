# Contributing

Methodological review is welcome, especially for target selection, comparison
with the authors' exact current preprocessing, and access to a legally reusable
brain matrix.

Please do not commit source workbooks, controlled data, model binaries, or
third-party code without an explicit compatible license. A change to lifespan
targets must cite a primary source and must be presented as a sensitivity
analysis, not silently replace the locked table.

Before opening a pull request:

```bash
.venv/bin/pytest
.venv/bin/python scripts/render_results.py
```

If the numerical pipeline changes, report the Gate 1 and Gate 2 outcomes and
explain whether female labels entered any new preprocessing or model-selection
step.

