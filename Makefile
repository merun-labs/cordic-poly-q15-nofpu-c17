CC ?= gcc
CFLAGS_TU = -O2 -std=c17 -Wall -Wextra -Werror
CFLAGS_BENCH = -O2 -std=c17 -Wall -Wextra -Werror -ffp-contract=off
LDFLAGS = -lm

all: cordic_bench

cordic_q15_tu.o: cordic_q15_tu.c cordic_q15.h cordic_q15_lut.h
	$(CC) $(CFLAGS_TU) -c cordic_q15_tu.c -o cordic_q15_tu.o

cordic_bench.o: cordic_bench.c cordic_q15.h
	$(CC) $(CFLAGS_BENCH) -c cordic_bench.c -o cordic_bench.o

cordic_bench: cordic_q15_tu.o cordic_bench.o
	$(CC) cordic_q15_tu.o cordic_bench.o $(LDFLAGS) -o cordic_bench

run: cordic_bench
	./cordic_bench

clean:
	rm -f cordic_q15_tu.o cordic_bench.o cordic_bench

.PHONY: all run clean
