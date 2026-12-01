# Contributing

## Branches

| Branch | Purpose | Rules (GitHub rulesets) |
|---|---|---|
| `main` | Released code | Changes only through a pull request with 1 (owner) approval. No force pushes or deletion. |
| `vectri-devs` | Shared branch for VECTRI developments. |
| `dynamic-demographics` | Shared branch for developments concerning the demographic model in the ABM.|
| `gui` | Shared development of the Python package and GUI (`python/`) | Changes only through a pull request; the tests must pass and review comments must be resolved. No force pushes or deletion. No one can bypass these rules. |
| your own branch | --- | None (push freely). |

Release tags (`v*`) cannot be moved or deleted.

## Working on the GUI

It is recommended to do "one task-one branch", for which:

```bash
git switch gui && git pull            # start from the latest gui
git switch -c gui-<short-task-name>   # one branch per task: gui-* for the GUI only, main-* if it changes the model too
# ... commit, and push the branch whenever you like ...
git push -u origin gui-<short-task-name>
```

Then open a pull request into `gui`. It can be merged once the (unit)tests pass and any review comments are resolved. Keep branches small and merge them within days. When `gui` is stable, it is merged into `main` through a pull request.

Never use `git push --force` on `gui` or `main`: it would delete the other person's commits.

## One branch per feature

A feature is one branch and one pull request, with everything it needs:

- **`gui-<task>`**: a change to the GUI and the Python package only. Its branch contains only files under
  `python/` (plus documentation).
- **`main-<task>`**: a change to the model (`src/`, including `src/deps/`, `utils/`, the `Makefile`), with the
  GUI changes that go with it, e.g. a new `&CONST` parameter and its slider, or a new `&OUTPUT` flag and its
  switch. The model change and its GUI counterpart are reviewed together, and the tests check that they agree.

Before opening a pull request, check with `git diff --stat origin/gui` that nothing is changed unintentionally
(for a `gui-*` branch, nothing outside `python/`). When the main checkout is busy, e.g. a calibration running
from it, work in a git worktree (`git worktree add ../MoBILE-<task> -b gui-<task> origin/gui`), and run the tests
there with `MOBILE` set to the worktree.

## Tests

`.github/workflows/python-tests.yml` runs the tests in `python/tests` on every pull request into
`gui` or `main`, and on every push to `gui`, with Python 3.11 and 3.13. The checks `test (3.11)` and
`test (3.13)` must pass before a pull request into `gui` can be merged. If the Python versions in the
workflow change, update the required checks in the `gui` ruleset as well.

Run them locally before opening a pull request, from the root of the repository:

```bash
pip install -e python
MOBILE=$PWD python -m unittest discover python/tests
```

They need no compiler and run no simulation. They check the package against the Fortran source
and the example data, so some fail on purpose when the model changes:

- a model default of a `&CONST` parameter changed, or a parameter added to or removed from `&CONST`: update
  its entry in `python/mobile/parameters.yaml` (and the counts of the parameters curated and shown in the
  test);
- a per-species value changed in VECTRI's `init_constants`: update `species` of that parameter in
  `parameters.yaml`;
- an `&OUTPUT` flag added or removed: update `OUTPUT_FLAGS` and `VARIABLE_FLAGS` in
  `python/mobile/layout.py`, `utils/output.txt`, and the count in the test.

They do not test the GUI in a browser, nor run the model: check those by hand. `python/GUI.md` describes
the GUI, and its Part IV how the package is organised and how the usual changes are made; update it in the
same pull request as the change it describes.

## Documentation

`.github/workflows/docs.yml` builds the FORD documentation of the source code (published on
GitHub Pages) and checks the Sphinx user documentation, which fails on any warning. Read the Docs
publishes the user documentation: https://mobile-ictp.readthedocs.io. Its page on the GUI
(`ReadTheDocs/docs/source/gui.rst`) is the user part of `python/GUI.md`: change them together.
