ifeq ($(OS),Windows_NT)
SHELL := bash.exe
else
SHELL := /bin/bash
endif

LIBNAME ?= drift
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
INSTALL_PROFILE ?= auto
BUILD_ENV ?= $(INSTALL_PROFILE)
PREFIX ?= $(CURDIR)

.PHONY: \
	all install install-local install-auto install-generic \
	build test clean package-sdist package-check

all: install

install:
	BUILD_PROFILE=$(BUILD_ENV) PREFIX=$(PREFIX) ./install.sh

install-local:
	BUILD_PROFILE=$(BUILD_ENV) PREFIX=$(CURDIR)/.local ./install.sh

install-auto:
	BUILD_PROFILE=auto PREFIX=$(PREFIX) ./install.sh

install-generic:
	BUILD_PROFILE=generic PREFIX=$(PREFIX) ./install.sh

build:
	$(FPM) build --profile $(PROFILE) --flag "-fPIC"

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
	rm -f drift/lib$(LIBNAME).so drift/lib$(LIBNAME).dylib drift/lib$(LIBNAME).dll
