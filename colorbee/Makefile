CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra

colorbee: colorbee.cpp parallel.hpp
	$(CXX) $(CXXFLAGS) -pthread $< -o $@
