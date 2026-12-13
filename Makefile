.PHONY: all install develop test clean

all: develop

install:
	python3 -m pip install .

develop:
	python3 -m pip install -e ".[test]"

test:
	python3 -m pytest

clean:
	rm -rf build *.egg-info cfsrouting/_core*.so
