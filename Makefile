SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c
PYTHON ?= python3
PAPER := Independent-Set-Boundary

.PHONY: check replay coverage paper
check:
	$(PYTHON) -B replay.py --standard-only

replay:
	$(PYTHON) -B replay.py

coverage:
	git ls-files | grep -vx 'SHA256SUMS' | LC_ALL=C sort | diff -u - <(cut -c67- SHA256SUMS | LC_ALL=C sort)
	sha256sum --quiet --check SHA256SUMS

paper:
	mkdir -p build
	cp docs/$(PAPER).tex build/
	cd build && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape $(PAPER).tex; done
