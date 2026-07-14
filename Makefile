.PHONY: all build test test-fast test-regression

all: build

build:
	$(MAKE) -C Source_code

test: test-regression

test-fast: test-regression

test-regression: build
	python3 Tests/run_regression_tests.py
