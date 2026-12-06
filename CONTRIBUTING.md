# Contributing

## Set up the checkout

Work from the repository root. Initialize the pinned `nanoblas` submodule after cloning and
update it after switching to a branch that changes its revision.

```sh
git submodule update --init --recursive
```

Choose the host build or the dev container below.

### Host build

Install a C++20 compiler, CMake 3.20 or newer, and Python 3 development headers with pybind11.
CMake must be able to find pybind11 for the Python interpreter it selects.

```sh
cmake -S . -B build/local -DCMAKE_BUILD_TYPE=Release
cmake --build build/local --parallel
ctest --test-dir build/local --output-on-failure
```

### Dev container

Use an editor that supports Dev Containers, or install the `devcontainer` CLI and a Docker
or Podman runtime. The [container definition](.devcontainer/devcontainer.json) uses Ubuntu
24.04 with the C++ and Python toolchain, plotting dependencies, Node.js 24, and Jupyter Book.
On creation it initializes the submodule and builds the Release targets under `build/container`.

```sh
devcontainer up --workspace-folder .
devcontainer exec --workspace-folder . cmake --build build/container --parallel
devcontainer exec --workspace-folder . ctest --test-dir build/container --output-on-failure
```

From a shell inside the container, omit the `devcontainer exec --workspace-folder .` prefix. Keep the two build directories separate because CMake caches toolchain paths.

## Tests and exercise results

CTest runs the convergence, stiff-problem, pendulum, Runge-Kutta and adaptive programs from the repository root. All except the pendulum write
`output_*.csv` there. To regenerate the figures after CTest, run the following from the root
with matplotlib available to Python.

```sh
python3 scripts/plot_order.py
python3 scripts/plot_stiff.py
./build/local/legendre
python3 scripts/plot_legendre.py
python3 scripts/plot_rk.py
python3 scripts/plot_adaptive.py
```

The [input validation test](src/test_input_validation.cpp) runs separately from CTest. It
covers invalid step sizes, time intervals, and initial states.

```sh
c++ -std=c++20 -Wall -Wextra src/test_input_validation.cpp -o build/local/test_inputs
./build/local/test_inputs
```

Use `build/container` in the standalone command if you built in the container. Find completed
exercises in [REPORT.md](REPORT.md) and record results and reproduction steps in
[`docs/tasks/`](docs/tasks/).

## Build and preview the documentation

The book uses Jupyter Book 2. On the host, install Node.js 24 and run
`npm install -g jupyter-book`. The dev container already provides both tools.
Run the strict HTML build from the repository root to reproduce the CI docs check.

```sh
(cd docs && jupyter-book build --html --strict)
```

For a live preview, run `jupyter-book start` from `docs/`. The table of contents in
[`docs/myst.yml`](docs/myst.yml) picks up Markdown pages under `docs/tasks/`.

## Git hooks

Enable the hooks once per clone. A mounted container shares the clone's Git configuration.

```sh
./.githooks/setup
```

The [hook runner](.githooks/run) configures and builds the Release targets and runs CTest for
both hooks. Pre-push clears the generated HTML build and then runs the strict book build.
Inside a dev container it uses `build/container`. On the host, it tries the dev container
when the CLI is available, then falls back to the host toolchain and `build/local` if the
container cannot start. The host pre-push check requires `jupyter-book` on PATH.

Run either hook manually from the repository root.

```sh
./.githooks/run pre-commit
./.githooks/run pre-push
```

## CI and pull requests

Open a PR against `main` with a conventional commit subject such as
`docs: explain the development workflow`. GitHub protects `main` with squash-only PR merges,
one approving review, resolved review threads, and up-to-date required checks.

The [CI workflow](.github/workflows/ci.yml) runs on PRs and can be dispatched manually. Both
jobs use GitHub-hosted Ubuntu runners.

- `build` checks out submodules recursively, installs the C++ and Python build dependencies,
  configures a Release build, compiles, and runs CTest.
- `docs` uses Node.js 24 to install Jupyter Book and run the strict HTML build with the
  repository name as the site base path.

The separate [Documentation workflow](.github/workflows/docs.yml) builds and deploys
`docs/_build/html` to GitHub Pages on pushes to `main` or manual dispatch. For a new fork,
enable Actions and set the Pages deployment source to GitHub Actions.
