# List available recipes
help:
    @just --list

# Install all dependencies (dev + all extras)
install:
    uv sync --all-extras

install-all: install

# Install minimal dependencies (no dev, no extras)
install-prod:
    uv sync --no-dev --frozen

# Sync dependencies
sync:
    uv sync

# Run tests (fast default: skips tests marked slow, 25 Hypothesis examples)
test:
	uv run pytest tests/

# Run every test like CI: slow tests included, 150 Hypothesis examples
test-all:
    RUN_SLOW=1 HYPOTHESIS_PROFILE=ci uv run pytest tests/

# Run all tests (slow included, like CI) with coverage
test-cov:
    RUN_SLOW=1 HYPOTHESIS_PROFILE=ci uv run pytest tests --cov=src/peptacular --cov-branch --cov-report=term-missing --cov-report=html --cov-report=xml --cov-report=json --junitxml=junit.xml -o junit_family=legacy
    uv run python scripts/check_branch_coverage.py

codecov-tests:
    RUN_SLOW=1 HYPOTHESIS_PROFILE=ci uv run pytest tests --cov --junitxml=junit.xml -o junit_family=legacy

# Clean build artifacts and cache
clean:
    find . -type d -name "__pycache__" -exec rm -rf {} + 2>/dev/null || true
    find . -type d -name ".pytest_cache" -exec rm -rf {} + 2>/dev/null || true
    find . -type d -name ".ruff_cache" -exec rm -rf {} + 2>/dev/null || true
    find . -type d -name "*.egg-info" -exec rm -rf {} + 2>/dev/null || true
    find . -type f -name "*.pyc" -delete
    find . -type f -name "*.pyo" -delete
    find . -type f -name ".coverage" -delete

# Run linter (same scope as CI)
lint:
    uv run ruff check src/ tests/

# Check formatting without writing files (same as CI)
format-check:
    uv run ruff format --check src/ tests/

# Format code
format:
    uv run ruff check --select I --fix src/ tests/ profile/
    uv run ruff check --select F401 --fix src/ tests/ profile/
    uv run ruff format src/ tests/ profile/

# ty type checking
ty:
    uv run ty check src/

# Run lint, format check, tests and type checking
check:
    just lint
    just format-check
    just test
    just ty

# Build documentation
docs:
    cd docs && uv run sphinx-build -W --keep-going -b html . _build/html

docs-test:
    cd docs && uv run sphinx-build -W --keep-going -b doctest . _build/doctest

# Clean documentation build
docs-clean:
    rm -rf docs/_build

# Build and open documentation
docs-open:
    just docs
    python -c "import webbrowser; webbrowser.open('file://{{justfile_directory()}}/docs/_build/html/index.html')"

# Fetch the two fonts the workflow figure is set in. Both are SIL OFL and are downloaded
# from a pinned release rather than committed; the checksums are the releases' own zips,
# so a changed file stops the build instead of restyling the figure.
paper-fonts:
    #!/usr/bin/env bash
    set -euo pipefail
    cd paper/figure
    mkdir -p fonts
    fetch() {
        url="$1"; zip="fonts/$2"; want="$3"; dest="fonts/$4"
        if [ ! -f "$zip" ]; then
            curl -sSLf -o "$zip" "$url"
        fi
        got="$(sha256sum "$zip" | cut -d' ' -f1)"
        if [ "$got" != "$want" ]; then
            echo "$zip: sha256 $got, expected $want" >&2
            exit 1
        fi
        rm -rf "$dest"
        unzip -q "$zip" -d "$dest"
    }
    fetch https://github.com/rsms/inter/releases/download/v4.0/Inter-4.0.zip \
        inter.zip ff970a5d4561a04f102a7cb781adbd6ac4e9b6c460914c7a101f15acb7f7d1a4 i
    fetch https://github.com/JetBrains/JetBrainsMono/releases/download/v2.304/JetBrainsMono-2.304.zip \
        jbm.zip 6f6376c6ed2960ea8a963cd7387ec9d76e3f629125bc33d1fdcd7eb7012f7bbf j

# Recompute the numbers in the workflow figure with the released version the paper
# describes, and cache them in paper/figure/data/stages.json. paper-figure never touches them.
paper-data version="5.2.0":
    uv run --isolated --no-project --with peptacular=={{version}} python paper/figure/compute.py paper/figure/data

# Draw the workflow figure (Figure 1) from the cached numbers in paper/figure/data
paper-figure: paper-fonts
    uv run --isolated --no-project --with matplotlib python paper/figure/draw.py paper/figures/workflow

# Count manuscript words the way the JOSS toolchain's pandoc reads them
paper-wordcount:
    @docker run --rm --volume {{justfile_directory()}}/paper:/data --user `id -u`:`id -g` --entrypoint pandoc openjournals/inara paper.md --from markdown --to plain | wc -w

# Build paper with Docker
paper:
    docker run --rm \
        --volume {{justfile_directory()}}/paper:/data \
        --user `id -u`:`id -g` \
        --env JOURNAL=joss \
        openjournals/inara

# Set the package version and synchronize citation metadata
set-version version:
    uv run --no-sync python scripts/release_version.py sync --set {{quote(version)}}

# Synchronize metadata after editing __version__ directly
sync-version:
    uv run --no-sync python scripts/release_version.py sync

# Verify package and citation versions
check-version:
    uv run --no-sync python scripts/release_version.py check

# Clean, install, and test
all:
    just clean
    just install
    just test

# Upgrade Python syntax to 3.12+
upgrade:
    @echo "Upgrading Python syntax to 3.12+..."
    @find src tests -name "*.py" -type f -exec uv run --python-preference managed pyupgrade --py312-plus {} +
    @echo "Python syntax upgraded to 3.12+"

# Run all Python examples
examples:
    #!/usr/bin/env bash
    set -euo pipefail
    for file in examples/*.py; do
        echo "Running $file..."
        uv run "$file"
    done
