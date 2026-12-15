CC ?= cc
AR ?= ar
CFLAGS ?= -O2 -std=gnu11 -Wall -Wextra
OPENMP ?=
LDLIBS ?= -lm

all: unified_codes

lib_unified.o: lib_unified.c common.h
	$(CC) $(CFLAGS) $(OPENMP) -DCOMMON_LIBRARY -Dnoize_run=uc_ag_run -Dcodes_run=uc_classical_run -Dnoize_decode=uc_ag_decode -c $< -o $@

lib_hu.o: lib_hu.c common.h
	$(CC) $(CFLAGS) $(OPENMP) -DCOMMON_LIBRARY -Dnoize_run=hu_ag_run -Dcodes_run=hu_classical_run -Dnoize_decode=hu_ag_decode -c $< -o $@

libunified.a: lib_unified.o
	$(AR) rcs $@ $^

libhu.a: lib_hu.o
	$(AR) rcs $@ $^

main.o: main.c common.h
	$(CC) $(CFLAGS) -c $< -o $@

unified_codes: main.o libunified.a libhu.a
	$(CC) $(CFLAGS) $(OPENMP) main.o libunified.a libhu.a $(LDLIBS) -o $@

clean:
	rm -f *.o *.a unified_codes

.PHONY: all clean
