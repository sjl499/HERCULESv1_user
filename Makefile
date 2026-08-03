.PHONY: all build test test-fast test-unit test-input-validation test-regression test-regression-keep test-regression-calibration test-asan

all: build

build:
	$(MAKE) -C Source_code

test: test-unit test-input-validation test-regression

test-fast: test

test-unit: build
	$(MAKE) -C Source_code test-eos test-thermo-profile test-cumulative-interpolation test-linear-interpolation test-pbar-recurrence test-angular-momentum

test-input-validation: build
	python3 Tests/test_input_validation.py
	python3 Tests/test_regression_comparison.py

test-regression: build
	python3 Tests/run_regression_tests.py

test-regression-keep: build
	python3 Tests/run_regression_tests.py --keep-workdir

test-regression-calibration: build
	python3 Tests/run_regression_tests.py --keep-workdir --tolerance-report ci-tolerance-report.json

test-asan:
	$(MAKE) -C Source_code asan
	python3 Tests/run_regression_tests.py --executable /tmp/hercules_asan --run-only
