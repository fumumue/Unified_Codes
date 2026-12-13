CC ?= gcc
CFLAGS ?= -O3 -std=gnu11 -Wall -Wextra
LDFLAGS ?=
LDLIBS ?= -lm

# Override X68K_CC with the compiler supplied by the target toolchain.
X68K_CC ?= m68k-unknown-elf-gcc
X68K_CFLAGS ?= -O2 -std=gnu99 -m68000 -Wall -Wextra
X68K_LDFLAGS ?=
X68K_LDLIBS ?= -lm

# OpenMP is optional. Use: make OPENMP=1
ifeq ($(OPENMP),1)
CFLAGS += -fopenmp
LDFLAGS += -fopenmp
endif

all: moffet hqc_rmrs_dfr concat_dfr concat_reliability_search bbgs_goppa_param_search

moffet: moffet_hu_complete_integrated.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr: hqc_rmrs_dfr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr-x68000: hqc_rmrs_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o hqc_rmrs_dfr_x68000 $< $(X68K_LDLIBS)

concat_dfr: concat_dfr.c
	$(CC) -O2 -std=c99 -Wall -Wextra $(LDFLAGS) -o $@ $< $(LDLIBS)

concat_dfr-x68000: concat_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o concat_dfr_x68000 $< $(X68K_LDLIBS)

concat_reliability_search: concat_reliability_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra -pedantic $(LDFLAGS) -o $@ $< $(LDLIBS)

concat_reliability_search-x68000: concat_reliability_search.c
	$(X68K_CC) $(X68K_CFLAGS) -m68000 $(X68K_LDFLAGS) -o concat_reliability_search_x68000 $< $(X68K_LDLIBS)

bbgs_goppa_param_search: bbgs_goppa_param_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra -pedantic $(LDFLAGS) -o $@ $<

bbgs_goppa_param_search-x68000: bbgs_goppa_param_search.c
	$(X68K_CC) -O2 -std=gnu99 -m68000 -Wall -Wextra $(X68K_LDFLAGS) -o bbgs_goppa_param_search_x68000 $<

clean:
	rm -f moffet hqc_rmrs_dfr hqc_rmrs_dfr_x68000 concat_dfr concat_dfr_x68000 concat_reliability_search concat_reliability_search_x68000 bbgs_goppa_param_search bbgs_goppa_param_search_x68000

.PHONY: all clean hqc_rmrs_dfr-x68000 concat_dfr-x68000 concat_reliability_search-x68000 bbgs_goppa_param_search-x68000
