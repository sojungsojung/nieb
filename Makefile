.PHONY: install install-dev test lint format example clean

install:
	python -m pip install -e .

install-dev:
	python -m pip install -e '.[dev,analysis]'

test:
	pytest -q

lint:
	ruff check src tests analysis/scripts

format:
	ruff format src tests analysis/scripts
	ruff check --fix src tests analysis/scripts

example:
	bash examples/run_quickstart.sh

clean:
	rm -rf build dist *.egg-info .pytest_cache .ruff_cache .mypy_cache htmlcov .coverage
	rm -rf examples/output
