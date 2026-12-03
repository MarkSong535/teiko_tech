PYTHON ?= python3
VENV ?= .venv
ENV_PYTHON = $(VENV)/bin/python
PORT ?= 8501

.PHONY: setup pipeline dashboard test clean

setup:
	$(PYTHON) -m venv $(VENV)
	$(ENV_PYTHON) -m pip install -r requirements.txt

pipeline:
	$(ENV_PYTHON) load_data.py
	$(ENV_PYTHON) -m immune_analysis.report

dashboard:
	$(ENV_PYTHON) -m streamlit run dashboard.py --server.headless true --server.address 127.0.0.1 --server.port $(PORT) --browser.gatherUsageStats false

test:
	$(ENV_PYTHON) -m unittest discover -s tests -v

# Generated files only. The source CSV, .env, and .venv stay where they are.
# A PostgreSQL schema left half built needs its own drop, see the README.
clean:
	rm -rf outputs cell-count.db
	find . -name __pycache__ -type d -not -path './$(VENV)/*' -exec rm -rf {} +
