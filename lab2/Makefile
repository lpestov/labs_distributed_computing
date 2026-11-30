CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -pedantic

# Apple Clang использует libomp из Homebrew. На Linux достаточно -fopenmp.
ifeq ($(shell uname -s),Darwin)
LIBOMP_PREFIX ?= $(shell brew --prefix libomp)
OMPFLAGS ?= -Xpreprocessor -fopenmp -I$(LIBOMP_PREFIX)/include -L$(LIBOMP_PREFIX)/lib -Wl,-rpath,$(LIBOMP_PREFIX)/lib -lomp
else
OMPFLAGS ?= -fopenmp
endif

.PHONY: all clean

all: task1_pi task4_option

task1_pi: task1_pi.cpp
	$(CXX) $(CXXFLAGS) task1_pi.cpp $(OMPFLAGS) -o $@

task4_option: task4_option.cpp normal_quantile.h
	$(CXX) $(CXXFLAGS) task4_option.cpp $(OMPFLAGS) -o $@

clean:
	rm -f task1_pi task4_option
