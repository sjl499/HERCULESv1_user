.PHONY: all build test test-fast test-unit test-regression test-asan

all: build

build:
	$(MAKE) -C Source_code

test: test-unit test-regression

test-fast: test

test-unit: build
	$(MAKE) -C Source_code test-eos test-thermo-profile

test-regression: build
	python3 Tests/run_regression_tests.py

test-asan:
	$(MAKE) -C Source_code asan
	python3 Tests/run_regression_tests.py --executable /tmp/hercules_asan --run-only
