ifeq ($(OS),Windows_NT)
SHELL := bash.exe
else
SHELL := /bin/bash
endif

ifneq ($(wildcard .venv/bin/python),)
PYTHON ?= $(CURDIR)/.venv/bin/python
else ifneq ($(wildcard .venv/Scripts/python.exe),)
PYTHON ?= $(CURDIR)/.venv/Scripts/python.exe
else
PYTHON ?= python
endif
ifneq ($(wildcard .venv/bin/fpm),)
FPM ?= $(CURDIR)/.venv/bin/fpm
else ifneq ($(wildcard .venv/Scripts/fpm.exe),)
FPM ?= $(CURDIR)/.venv/Scripts/fpm.exe
else
FPM ?= fpm
endif
PROFILE ?= release

.PHONY: all build test clean package-sdist package-check

all: build

build:
	$(FPM) build --profile $(PROFILE)

test:
	$(FPM) test --profile debug

package-sdist:
	$(PYTHON) -m pip install --upgrade build
	rm -rf dist
	cd .. && $(PYTHON) -m build --sdist "$(CURDIR)" --outdir "$(CURDIR)/dist"

package-check: package-sdist
	$(PYTHON) -m pip install --upgrade twine
	$(PYTHON) -m twine check dist/*

clean:
	$(FPM) clean --skip
	rm -rf build dist *.egg-info lib
