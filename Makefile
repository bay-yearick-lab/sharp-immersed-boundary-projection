PY ?= python

.PHONY: verify test bench figures

verify:            ## headline check: recorded orders + interpolation operator properties
	$(PY) -m sharpib.verify

test:
	$(PY) -m pytest -q

bench:
	$(PY) benchmarks/bench_interpolation.py

figures:
	$(PY) tools/make_readme_assets.py
