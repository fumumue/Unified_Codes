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

all: unified_codes moffet hqc_rmrs_dfr concat_dfr concat_family_search hermitian_goppa_shortening_search miura_c34_verify

unified_codes: unified_codes.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

moffet: moffet_hu_complete_integrated.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr: hqc_rmrs_dfr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

hqc_rmrs_dfr-x68000: hqc_rmrs_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o hqc_rmrs_dfr_x68000 $< $(X68K_LDLIBS)

concat_dfr: concat_dfr.c
	$(CC) -O2 -std=c99 -Wall -Wextra $(LDFLAGS) -o $@ $< $(LDLIBS)

concat_family_search: concat_family_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra $(LDFLAGS) -o $@ $< $(LDLIBS)

hermitian_goppa_shortening_search: hermitian_goppa_shortening_search.c
	$(CC) -O2 -std=c99 -Wall -Wextra -pedantic $(LDFLAGS) -o $@ $< $(LDLIBS)

miura_c34_verify: miura_c34_verify.c
	$(CC) -O2 -std=c99 -Wall -Wextra $(LDFLAGS) -o $@ $<

concat_family_search-x68000: concat_family_search.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o concat_family_search_x68000 $< $(X68K_LDLIBS)

concat_dfr-x68000: concat_dfr.c
	$(X68K_CC) $(X68K_CFLAGS) $(X68K_LDFLAGS) -o concat_dfr_x68000 $< $(X68K_LDLIBS)

test-concat-noise-models: unified_codes test_concat_noise_models.sh
	sh test_concat_noise_models.sh ./unified_codes

test-goppa-shortening: unified_codes test_goppa_shortening_dimension.sh
	sh test_goppa_shortening_dimension.sh ./unified_codes

compare-concat-noise-models: unified_codes compare_concat_noise_models.sh
	sh compare_concat_noise_models.sh 1000 123

test-concat-dfr: concat_dfr test_concat_dfr.sh
	sh test_concat_dfr.sh ./concat_dfr

test-family-dfr: concat_family_search test_concat_family_search.sh
	sh test_concat_family_search.sh ./concat_family_search

test-miura-c34: miura_c34_verify test_miura_c34_verify.sh
	sh test_miura_c34_verify.sh ./miura_c34_verify

test-hermitian-goppa-search: hermitian_goppa_shortening_search test_hermitian_goppa_shortening_search.sh
	sh test_hermitian_goppa_shortening_search.sh ./hermitian_goppa_shortening_search

test-auto-family-dfr: concat_family_search search_concat_auto.sh test_search_concat_auto.sh
	sh test_search_concat_auto.sh ./concat_family_search

test-hqc-rmrs-dfr: hqc_rmrs_dfr test_hqc_rmrs_dfr.sh
	sh test_hqc_rmrs_dfr.sh ./hqc_rmrs_dfr

test-rmrs-reverse-search: hqc_rmrs_dfr concat_family_search rmrs_reverse_search.sh test_rmrs_reverse_search.sh
	sh test_rmrs_reverse_search.sh

test-hqc-levels-reverse-search: hqc_rmrs_dfr concat_family_search hqc_levels_reverse_search.sh test_hqc_levels_reverse_search.sh
	sh test_hqc_levels_reverse_search.sh

test-ag-concat-alternant: moffet test_ag_concat_alternant.sh
	sh test_ag_concat_alternant.sh ./moffet

clean:
	rm -f unified_codes moffet hqc_rmrs_dfr hqc_rmrs_dfr_x68000 concat_dfr concat_dfr_x68000 concat_family_search concat_family_search_x68000 hermitian_goppa_shortening_search miura_c34_verify

.PHONY: all clean compare-concat-noise-models test-concat-noise-models test-concat-dfr test-hqc-rmrs-dfr test-rmrs-reverse-search test-hqc-levels-reverse-search test-ag-concat-alternant test-family-dfr test-miura-c34 test-auto-family-dfr test-hermitian-goppa-search test-goppa-shortening hermitian_goppa_shortening_search hqc_rmrs_dfr-x68000 concat_dfr-x68000 concat_family_search-x68000
