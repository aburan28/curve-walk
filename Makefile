CXX ?= c++
CXXFLAGS ?= -std=c++17 -O3 -march=native -pthread -Wall -Wextra

.PHONY: all test scanner clean

all: scanner

scanner: cpp/r1_div_scan

cpp/r1_div_scan: cpp/r1_div_scan.cpp
	$(CXX) $(CXXFLAGS) cpp/r1_div_scan.cpp -o cpp/r1_div_scan

test: scanner
	python3 -m unittest -v
	./cpp/r1_div_scan --max-n 10000 --out-dir /tmp

clean:
	rm -rf cpp/r1_div_scan __pycache__
