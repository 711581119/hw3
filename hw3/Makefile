CC = cc
CFLAGS = -std=c11 -O2 -Wall -Wextra -Wpedantic
LDLIBS = -lm

.PHONY: all test demo plots
all: hw3

hw3: hw3.c

test: hw3
	mkdir -p results
	./hw3 selftest results > results/selftest.txt
	cat results/selftest.txt

# Keep an existing user-supplied input.wav.
input.wav: hw3
	test -f input.wav || ./hw3 demo input.wav

demo: hw3 input.wav test
	./hw3 convert input.wav output.wav > results/conversion.txt
	./hw3 analyze input.wav output.wav results
	cat results/conversion.txt

plots: demo
	python3 plot_results.py
