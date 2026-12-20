CC ?= gcc
CFLAGS ?= -O3 -march=native -fopenmp
all: build/dnadec build/libcons.so build/libldpc.so build/chk.bin build/kdec
build:
	mkdir -p build
build/dnadec: src/dnadec.c src/cons.c src/splice.c | build
	$(CC) $(CFLAGS) -Isrc -o $@ src/dnadec.c -lm
build/libcons.so: src/cons.c src/splice.c | build
	$(CC) $(CFLAGS) -shared -fPIC -Isrc -o $@ src/cons.c -lm
build/libldpc.so: src/ldpc.c | build
	$(CC) $(CFLAGS) -shared -fPIC -o $@ src/ldpc.c -lm
build/chk.bin: py/codec.py | build
	cd py && python3 -c "from codec import chk_table; import numpy as np; chk_table().astype(np.uint8).tofile('../build/chk.bin')"
build/kdec: decay/src/kdec.c | build
	$(CC) $(CFLAGS) -o $@ decay/src/kdec.c -lm
clean:
	rm -rf build
