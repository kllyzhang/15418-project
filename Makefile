OS := $(shell uname)
MATRIX_DIR = data/input/matrices
CACHE_DIR = data/input/cache
CHUNK_SIZE = 40m
FILES = Makefile \
	include/*.h \
	src/*.cpp \
	apps/converter.cpp \
	apps/solver.cpp

CXX = g++
CXXFLAGS = -Wall -O3 -std=c++17 -m64 -Iinclude
ifeq ($(OS), Darwin)
CXXFLAGS += -Xpreprocessor -fopenmp
CXXFLAGS += -I/opt/homebrew/opt/libomp/include
LDFLAGS += -L/opt/homebrew/opt/libomp/lib
LDLIBS += -lomp
else
CXXFLAGS += -fopenmp
LDFLAGS += -fopenmp
endif

SOLVER_OBJS = build/csr.o build/sequential.o build/level.o \
              build/task_graph.o build/sync_sparse.o build/barrier_list.o

.PHONY: all clean split-csr join-csr clean/output handin

all: bin/converter bin/solver

bin/converter: apps/converter.cpp build/csr.o
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

bin/solver: apps/solver.cpp $(SOLVER_OBJS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

build/%.o: src/%.cpp	
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -c $< -o $@

build/apps/%.o: apps/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -c $< -o $@

split-csr:
	@mkdir -p $(MATRIX_DIR)
	@for file in $(CACHE_DIR)/*.csrbin; do \
		[ -f "$$file" ] || continue; \
		name=$$(basename "$$file" .csrbin); \
		echo "Splitting $$name..."; \
		split -d -b $(CHUNK_SIZE) -a 2 "$$file" \
			"$(MATRIX_DIR)/$$name.csrbin.part"; \
	done

join-csr:
	@mkdir -p $(CACHE_DIR)
	@for file in $(MATRIX_DIR)/*.csrbin.part00; do \
		[ -f "$$file" ] || continue; \
		prefix=$${file%00}; \
		name=$$(basename "$$prefix" .part); \
		echo "Joining $$name..."; \
		cat "$${prefix}"* > "$(CACHE_DIR)/$$name"; \
	done

clean:
	rm -rf build bin

clean/output:
	find data/output -mindepth 1 -delete

handin: $(FILES)
	tar czf handin.tgz $(FILES)
