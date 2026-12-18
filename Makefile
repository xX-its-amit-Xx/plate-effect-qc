# one command reproduces every number: make all
all: data test bench analyze
data:    ; python scripts/fetch_data.py --per-source 8
test:    ; python -m pytest -q tests
bench:   ; python scripts/run_benchmarks.py && python scripts/run_column_dose.py
analyze: ; python scripts/analyze.py
