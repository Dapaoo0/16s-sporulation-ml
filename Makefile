.PHONY: setup download prepare eda features evaluate report test verify all

setup:
	python -m pip install -r requirements.txt

download:
	python scripts/download_data.py

prepare:
	python scripts/prepare_data.py

eda:
	python scripts/generate_eda.py

features:
	python scripts/build_features.py

evaluate:
	python scripts/train_evaluate.py

report:
	python scripts/generate_report_tables.py

test:
	python -m pytest -q

verify:
	python scripts/verify_release.py

all: download prepare eda features evaluate report verify

