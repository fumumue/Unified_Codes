CC ?= cc
CPPFLAGS ?= -Iport
CFLAGS ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
LDFLAGS ?=
LDLIBS ?=

BUILD_DIR := build
PORT_SRC := port/uc_port_posix.c
TEST_SRC := tests/port_smoke.c
TEST_BIN := $(BUILD_DIR)/port_smoke

.PHONY: all check clean

all: $(TEST_BIN)

$(BUILD_DIR):
	mkdir -p $@

$(TEST_BIN): $(PORT_SRC) $(TEST_SRC) port/uc_port.h | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $(PORT_SRC) $(TEST_SRC) $(LDLIBS)

check: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	rm -rf $(BUILD_DIR)
