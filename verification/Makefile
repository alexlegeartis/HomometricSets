# Homometric sets of six, seven and eight points.
.DEFAULT_GOAL := quick
.NOTPARALLEL:
.PHONY: exceptions quick all check cached compress counts regenerate direct alternative plain
CXX ?= g++
PYTHON ?= python3
THREADS ?= 6
FLAGS = -O3 -march=native -std=c++17 -Wall -Wextra -fopenmp $(EXTRA)
SAN = -fsanitize=undefined -fno-sanitize-recover=all
export OMP_NUM_THREADS := $(THREADS)
export OMP_STACKSIZE := 32M
export PYTHONDONTWRITEBYTECODE := 1
export LC_ALL := C
WEIGHTS = 6 7 8
SHARED6 = 2 3 4 6
SHARED7 = 2 3 4 5 7
SHARED8 = 2 3 4 5 6 8
.PRECIOUS: build/search% build/words% build/extract% build/index%.so build/private%
build:
	mkdir -p build
build/words%: patterns.py | build
	$(PYTHON) patterns.py $* >$@.tmp && mv $@.tmp $@
build/search%: search.cpp | build
	$(CXX) $(FLAGS) -DNOTES=$* $< -o $@
build/extract%: extract.cpp | build
	$(CXX) $(FLAGS) -DNOTES=$* -DPRIME=11 $< -o $@
build/index%.so: index.cpp | build
	$(CXX) $(FLAGS) $(SAN) -DNOTES=$* -shared -fPIC $< -o $@
build/private%: witnesses.cpp | build
	$(CXX) $(FLAGS) $(SAN) -DNOTES=$* $< -o $@
search-%: build/search% build/words%
	set -e; for j in $(SHARED$*); do grep "^$$j " build/words$* >build/input$*-$$j; build/search$* <build/input$*-$$j >build/raw$*-$$j.tmp; mv build/raw$*-$$j.tmp build/raw$*-$$j; done
.PHONY: unpack
unpack: | build
	$(PYTHON) unpack.py
graphs-%: build/extract% unpack
	build/extract$* build/reference/raw$*-* >build/basis$*
	cd build && WEIGHT=$* $(PYTHON) ../convert.py $*
formula-%: | build
	WEIGHT=$* $(PYTHON) coordinates.py
	WEIGHT=$* $(PYTHON) compress.py
compute-%: build/index%.so
	WEIGHT=$* $(PYTHON) lattice.py build/flats$*.json
	WEIGHT=$* $(PYTHON) series.py build/flats$*.json build/counts$*.json
alternative-%: build/extract%
	$(CXX) $(FLAGS) alternative$*.cpp -o build/alt$*
	build/alt$* >build/other$*
	build/extract$* build/other$* >build/basis$*
	cd build && WEIGHT=$* $(PYTHON) ../convert.py $*
	cmp pairs$*.json build/pairs$*.json
quick: build/private6 build/private7 build/private8
	$(PYTHON) verify.py
	set -e; for k in $(WEIGHTS); do $(PYTHON) witnesses.py $$k; done
	$(PYTHON) audit.py
check: quick
	set -e; for k in $(WEIGHTS); do WEIGHT=$$k $(PYTHON) edges.py; done
regenerate: unpack search-6 search-7 search-8
	set -e; for f in build/reference/raw*-*; do cmp $$f build/$$(basename $$f); done
cached: graphs-6 graphs-7 graphs-8
	set -e; for k in $(WEIGHTS); do cmp pairs$$k.json build/pairs$$k.json; done
compress: formula-6 formula-7 formula-8 build/private6 build/private7 build/private8
	set -e; for k in $(WEIGHTS); do cmp map$$k.json build/map$$k.json; cmp templates$$k.json build/templates$$k.json; $(PYTHON) witnesses.py $$k --generate; cmp witnesses$$k.txt build/witnesses$$k.txt; done
counts: compute-6 compute-7 compute-8
	set -e; for k in $(WEIGHTS); do cmp reference/flats$$k.json build/flats$$k.json; cmp counts$$k.json build/counts$$k.json; done
plain: build/index6.so build/index7.so build/index8.so
	set -e; for k in $(WEIGHTS); do WEIGHT=$$k $(PYTHON) lattice.py build/plain$$k.json --plain; cmp build/plain$$k.json reference/flats$$k.json; done
exceptions: | build
	set -e; for k in $(WEIGHTS); do WEIGHT=$$k $(PYTHON) blocks.py $$k; cmp exceptions$$k.json build/exceptions$$k.json; done
direct: | build
	$(CXX) $(FLAGS) brute.cpp -o build/brute
	build/brute >build/direct.txt
	cmp direct.txt build/direct.txt
	$(CXX) $(FLAGS) direct6.cpp -o build/six
	build/six 100 >build/direct6.txt
	cmp direct6.txt build/direct6.txt
alternative: alternative-6 alternative-7
all: cached compress counts exceptions check direct
