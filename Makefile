CC ?= gcc
CFLAGS ?= -O3 -std=gnu11 -Wall -Wextra
LDFLAGS ?=
LDLIBS ?= -lm

# OpenMP is optional. Use: make OPENMP=1
ifeq ($(OPENMP),1)
CFLAGS += -fopenmp
LDFLAGS += -fopenmp
endif

all: moffet hqc_rmrs_dfr

moffet: moffet_hu_complete_integrated.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr: hqc_rmrs_dfr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f moffet hqc_rmrs_dfr

.PHONY: all clean
