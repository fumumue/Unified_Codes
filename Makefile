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

all: moffet hqc_rmrs_dfr concat_dfr concat_search concat_family_search

moffet: moffet_hu_complete_integrated.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr: hqc_rmrs_dfr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr-x68000: hqc_rmrs_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o hqc_rmrs_dfr_x68000 $< $(X68K_LDLIBS)

concat_dfr: concat_dfr.c
	$(CC) -O2 -std=c99 -Wall -Wextra $(LDFLAGS) -o $@ $< $(LDLIBS)

concat_search: concat_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra -pedantic $(LDFLAGS) -o $@ $< $(LDLIBS)

concat_search-x68000: concat_search.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o concat_search_x68000 $< $(X68K_LDLIBS)

concat_dfr-x68000: concat_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o concat_dfr_x68000 $< $(X68K_LDLIBS)

test-hqc-rmrs: hqc_rmrs_dfr
	@./hqc_rmrs_dfr --preset hqc1 --target-dfr 1 --ram-kb 1024 --max-r 8 --top 5 | awk -F, '/^[1-5],/ { n++ } END { if (n != 5) { print "FAIL: expected 5 candidate rows, got " n; exit 1 } }'
	@echo "HQC RMRS top-5 regression: PASS"

test-concat-search: concat_search
	@./concat_search --channel-p 0.001 --target-dfr 1 --rate-min 0.01 --rate-max 0.99 --inner-family rm --outer-family rs --top 3 | awk -F, '/^[0-9]+,/ { n++ } END { if (n < 1) { print "FAIL: no reverse-search candidate"; exit 1 } }'
	@echo "Concatenated-code reverse-search smoke test: PASS"

clean:
	rm -f moffet hqc_rmrs_dfr hqc_rmrs_dfr_x68000 concat_dfr concat_dfr_x68000 concat_search concat_family_search concat_search_x68000

.PHONY: test-family-dfr all clean test-hqc-rmrs test-concat-search hqc_rmrs_dfr-x68000 concat_dfr-x68000 concat_search-x68000

concat_family_search: concat_family_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra -pedantic $(LDFLAGS) -o $@ $< $(LDLIBS)

test-family-dfr: concat_family_search test_concat_family_search.sh
	sh test_concat_family_search.sh ./concat_family_search

