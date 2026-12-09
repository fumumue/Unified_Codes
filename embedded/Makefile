# Plain GNU Makefile. No Autoconf or Automake required.
# Override CC on the command line for the X68000 GCC toolchain:
#   make clean check-gf CC=m68k-xelf-gcc
#
# The finite-field core is kept C89-compatible. The POSIX smoke test is a
# host-only helper and is built separately with C99/POSIX support.

CC = gcc
CFLAGS = -O2 -std=c89 -Wall -Wextra
CPPFLAGS = -Icore -Iport
PORT_CFLAGS = -O2 -std=c99 -Wall -Wextra -D_POSIX_C_SOURCE=200809L

BUILD_DIR = build
GF_SRC = core/uc_gf.c
GF_TEST_SRC = tests/gf_test.c
GF_TEST_BIN = $(BUILD_DIR)/gf_test
PORT_SRC = port/uc_port_posix.c
PORT_TEST_SRC = tests/port_smoke.c
PORT_TEST_BIN = $(BUILD_DIR)/port_smoke

.PHONY: all check check-gf check-port clean

all: $(GF_TEST_BIN)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(GF_TEST_BIN): $(GF_SRC) $(GF_TEST_SRC) core/uc_gf.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $(GF_SRC) $(GF_TEST_SRC)

$(PORT_TEST_BIN): $(PORT_SRC) $(PORT_TEST_SRC) port/uc_port.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(PORT_CFLAGS) -o $@ $(PORT_SRC) $(PORT_TEST_SRC)

check: check-gf

check-gf: $(GF_TEST_BIN)
	./$(GF_TEST_BIN)

check-port: $(PORT_TEST_BIN)
	./$(PORT_TEST_BIN)

clean:
	rm -rf $(BUILD_DIR)
