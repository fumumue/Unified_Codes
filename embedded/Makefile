# Hand-written GNU Makefile. No Autoconf or Automake.
# Examples:
#   make clean check
#   make host
#   make x68000-obj CC=m68k-elf-gcc
#   make x68000 CC=m68k-elf-gcc
#
# The full Unified_Codes source uses GNU C99 features. It is not C89.

CC = gcc
CPPFLAGS = -Icore -Iport
CFLAGS = -O2 -std=gnu99 -Wall -Wextra -Wno-unknown-pragmas
# Initial bounded profile; adjust after measuring the actual X68000 RAM map.
X68K_CPPFLAGS = -DMAXB=4096 -DMAXT=256 -DMAXGENUS=4096
X68K_CFLAGS = -m68000 -O2 -std=gnu99 -Wall -Wextra -Wno-unknown-pragmas -DUC_X68000
LDLIBS = -lm

BUILD_DIR = build
GF_SRC = core/uc_gf.c
GF_TEST_SRC = tests/gf_test.c
GF_TEST_BIN = $(BUILD_DIR)/gf_test
PORT_SRC = port/uc_port_posix.c
PORT_TEST_SRC = tests/port_smoke.c
PORT_TEST_BIN = $(BUILD_DIR)/port_smoke
CORE_SRC = ../unified_codes.c
HOST_BIN = $(BUILD_DIR)/unified_codes_host
X68K_BIN = $(BUILD_DIR)/unified_codes_x68000
X68K_OBJ = $(BUILD_DIR)/unified_codes_x68000.o

.PHONY: all check check-all check-gf check-port host x68000 x68000-obj clean

all: $(GF_TEST_BIN)

# Run every host-side embedded-port test (GF core + POSIX adapter).
check-all: check-gf check-port

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(GF_TEST_BIN): $(GF_SRC) $(GF_TEST_SRC) core/uc_gf.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) -O2 -std=gnu99 -Wall -Wextra -o $@ $(GF_SRC) $(GF_TEST_SRC)

$(PORT_TEST_BIN): $(PORT_SRC) $(PORT_TEST_SRC) port/uc_port.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) -O2 -std=gnu99 -Wall -Wextra -D_POSIX_C_SOURCE=200809L -o $@ $(PORT_SRC) $(PORT_TEST_SRC)

$(HOST_BIN): $(CORE_SRC) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -o $@ $(CORE_SRC) $(LDLIBS)

$(X68K_OBJ): $(CORE_SRC) | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(X68K_CPPFLAGS) $(X68K_CFLAGS) -c $(CORE_SRC) -o $@

$(X68K_BIN): $(CORE_SRC) | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(X68K_CPPFLAGS) $(X68K_CFLAGS) -o $@ $(CORE_SRC) $(LDLIBS)

check: check-gf

check-gf: $(GF_TEST_BIN)
	./$(GF_TEST_BIN)

check-port: $(PORT_TEST_BIN)
	./$(PORT_TEST_BIN)

host: $(HOST_BIN)

x68000-obj: $(X68K_OBJ)

x68000: $(X68K_BIN)

clean:
	rm -rf $(BUILD_DIR)
