.PHONY: all test results paper clean
all: test results paper
test:    ; python -m pytest -v
results: ; cd src && python -m stirling.run_all
paper:   ; python paper/build_paper.py
clean:   ; rm -rf results/figures cad/parts cad/*.stl .pytest_cache
