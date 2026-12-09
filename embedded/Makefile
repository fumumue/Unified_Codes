CC ?= cc
CPPFLAGS ?= -Iport -Icore
CFLAGS ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
LDFLAGS ?=
LDLIBS ?=

BUILD_DIR := build
PORT_SRC := port/uc_port_posix.c
PORT_TEST_SRC := tests/port_smoke.c
GF_SRC := core/uc_gf.c
GF_TEST_SRC := tests/gf_test.c
PORT_TEST_BIN := $(BUILD_DIR)/port_smoke
GF_TEST_BIN := $(BUILD_DIR)/gf_test

.PHONY: all check check-port check-gf clean

all: $(PORT_TEST_BIN) $(GF_TEST_BIN)

$(BUILD_DIR):
	mkdir -p $@

$(PORT_TEST_BIN): $(PORT_SRC) $(PORT_TEST_SRC) port/uc_port.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $(PORT_SRC) $(PORT_TEST_SRC) $(LDLIBS)

$(GF_TEST_BIN): $(GF_SRC) $(GF_TEST_SRC) core/uc_gf.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $(GF_SRC) $(GF_TEST_SRC) $(LDLIBS)

check: check-port check-gf

check-port: $(PORT_TEST_BIN)
	./$(PORT_TEST_BIN)

check-gf: $(GF_TEST_BIN)
	./$(GF_TEST_BIN)

clean:
	rm -rf $(BUILD_DIR)
