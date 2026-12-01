# Repository Guidelines

## Project Structure

This repository reproduces Figures 3 and 4 of the Anyon Zeno effect paper. The root-level `model.mjs` implements the shared scattering model, average channel, and trajectory simulation. `reproduce.mjs` generates figure data, and `plot.py` renders it. `edge_continuum.py` runs the open-system extension documented in `EDGE_CONTINUUM.md`. The `author/` directory holds the original data and checksum manifest. The paper PDF is kept locally at `author/paper.pdf` and ignored by Git. The [README](README.md) links to the paper on arXiv. Generated CSV, JSON, PNG, and SVG files belong in `results/`.

## Development Commands

Run from the repository root with Node.js 20+ and Python 3. The JavaScript scripts use Node’s standard library.

- `python -m pip install numpy matplotlib` installs the Python dependencies.
- `node reproduce.mjs` regenerates the simulation data. The default Figure 3(d) run simulates 64 million scattering events per trajectory across 16 trajectories.
- `node compare.mjs` verifies author data checksums and writes point-by-point comparisons.
- `python plot.py` renders Figures 3 and 4 from the CSV files in `results/`. Run reproduction and comparison first when regenerating the inputs.
- `python edge_continuum.py` runs the extension, checks numerical invariants, and generates its figures.

## Coding Style

Use four spaces for indentation and follow the surrounding code. Use ES modules (`.mjs`), single quotes, semicolons, and `camelCase` for JavaScript helpers. Use `snake_case` in Python. Keep published symbols where they connect code to the derivation, and document phase conventions, units, and fixed seeds when changing the model.

## Testing

Run `node validate_trajectories.mjs` for independent trajectory checks and `python verify_kraus.py` for the direct Kraus-channel check. The scripts use Node’s strict assertions and Python assertions, with numerical tolerances in the scripts. For model changes, also rerun the reproduction and author comparison and review the validation JSON in `results/`.

## Commits and Pull Requests

Use a short, imperative commit subject. In a pull request, describe the model or workflow change, list the checks run, and link any relevant issue. Include updated figures or numerical comparisons when the change affects scientific output. Preserve original author data and record inferred coordinate conversions in the comparison workflow.
