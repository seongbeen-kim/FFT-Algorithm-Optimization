CC ?= gcc
CFLAGS ?= -O3 -std=c11 -D_POSIX_C_SOURCE=200809L -Wall -Wextra -Wpedantic
CORE=src/baseline.c src/fft.c src/dag.c src/cache.c
HEADERS=src/fft.h src/ad_fwfft.h
.PHONY: all test run clean
all: experiment verify
experiment: $(CORE) src/original.c src/ad_fwfft.c src/experiment.c $(HEADERS)
	$(CC) $(CFLAGS) $(CORE) src/ad_fwfft.c src/experiment.c -lm -o $@
verify: $(CORE) src/original.c src/ad_fwfft.c src/verify.c $(HEADERS)
	$(CC) $(CFLAGS) $(CORE) src/ad_fwfft.c src/verify.c -lm -o $@
test: verify
	./verify
run: experiment
	mkdir -p results
	./experiment > results/benchmark.csv 2> results/training.txt
clean:
	rm -f experiment verify verify_san
