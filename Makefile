.PHONY: install fetch analyse reports test verify

install:
	python3.12 -m venv .venv
	.venv/bin/pip install -e '.[dev]'

fetch:
	.venv/bin/python scripts/fetch_data.py

analyse:
	.venv/bin/python scripts/run_all.py --workbook data/raw/ACEL-24-e14465-s003.xlsx

reports:
	.venv/bin/python scripts/render_results.py

test:
	.venv/bin/pytest

verify: test reports
	.venv/bin/python -m compileall -q src scripts tests
