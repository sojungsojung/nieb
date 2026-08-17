# Contributing

1. Open an issue describing the scientific or software change.
2. Create a focused branch and add tests for changed numerical behavior.
3. Run `pytest` and `ruff check src tests analysis/scripts`.
4. Do not commit controlled-access data, credentials, or participant-level
   information.
5. Changes to equations, defaults, or reference targets require approval from
   both manuscript authors and should be documented in `CHANGELOG.md`.
