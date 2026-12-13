PYTHON  ?= python
DOCS    := docs/source
BUILD   := docs/build

.PHONY: help install dev test docs serve clean clean-all benchmarks

help:
	@echo "Targets:"
	@echo "  install     install the package"
	@echo "  dev         install the package with docs dependencies"
	@echo "  test        run the test suite"
	@echo "  docs        build the HTML documentation"
	@echo "  serve       serve the docs at http://localhost:8000"
	@echo "  benchmarks  run the benchmark scripts"
	@echo "  clean       remove the docs build"
	@echo "  clean-all   remove all build and cache files"

install:
	$(PYTHON) -m pip install -e .

dev: install
	$(PYTHON) -m pip install pytest -r docs/requirements.txt

test:
	$(PYTHON) -m pytest -q

docs:
	sphinx-build -W --keep-going -b html $(DOCS) $(BUILD)

serve: docs
	$(PYTHON) -m http.server 8000 --directory $(BUILD)

benchmarks:
	$(PYTHON) benchmarks/runtime/benchmark_runtime.py
	$(PYTHON) benchmarks/lorentzian/reproduce_lorentzian.py

clean:
	rm -rf $(BUILD)

clean-all: clean
	rm -rf build dist *.egg-info src/*.egg-info .pytest_cache
	find . -name __pycache__ -type d -prune -exec rm -rf {} +