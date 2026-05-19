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
BUILD_ENV ?= auto
ENABLE_HDF5 ?= auto
ENABLE_MPI_RUNTIME ?= auto
OPENMP ?= 0
NOIPO ?= 0
OPTREPORT_DIR ?= build/opt-report
FPM_ENV ?= $(CURDIR)/scripts/fpm-env.sh

.PHONY: all build check opt-report test clean package-sdist package-check

all: build

build:
	BUILD_ENV=$(BUILD_ENV) ENABLE_HDF5=$(ENABLE_HDF5) ENABLE_MPI_RUNTIME=$(ENABLE_MPI_RUNTIME) OPENMP=$(OPENMP) NOIPO=$(NOIPO) PROFILE=$(PROFILE) FPM=$(FPM) $(FPM_ENV) build

check:
	BUILD_ENV=$(BUILD_ENV) ENABLE_HDF5=$(ENABLE_HDF5) ENABLE_MPI_RUNTIME=$(ENABLE_MPI_RUNTIME) OPENMP=$(OPENMP) NOIPO=1 PROFILE=$(PROFILE) FPM=$(FPM) $(FPM_ENV) build

opt-report:
	BUILD_ENV=$(BUILD_ENV) ENABLE_HDF5=$(ENABLE_HDF5) ENABLE_MPI_RUNTIME=$(ENABLE_MPI_RUNTIME) OPENMP=$(OPENMP) OPTREPORT=1 OPTREPORT_DIR=$(OPTREPORT_DIR) PROFILE=$(PROFILE) FPM=$(FPM) $(FPM_ENV) build

test:
	BUILD_ENV=$(BUILD_ENV) ENABLE_HDF5=$(ENABLE_HDF5) ENABLE_MPI_RUNTIME=$(ENABLE_MPI_RUNTIME) OPENMP=$(OPENMP) NOIPO=1 PROFILE=debug FPM=$(FPM) $(FPM_ENV) test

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
