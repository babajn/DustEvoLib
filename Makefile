CC ?= cc
AR ?= ar
CFLAGS ?= -O2
BUILD_DIR ?= build
VALIDATION_CFLAGS ?= -fno-fast-math
ARITHMETIC ?= portable

# The production modes express the rounding order observed in the host builds.
ifeq ($(ARITHMETIC),asura-intel)
LEGACY_CPPFLAGS := -DDUSTLIB_ASURA_INTEL_ARITHMETIC
else ifeq ($(ARITHMETIC),one-zone-gcc)
LEGACY_CPPFLAGS := -DDUSTLIB_ONE_ZONE_GCC_ARITHMETIC
else ifneq ($(ARITHMETIC),portable)
$(error ARITHMETIC must be portable, asura-intel, or one-zone-gcc)
endif
LEGACY_CFLAGS := $(VALIDATION_CFLAGS) -ffp-contract=off

CONFIGURATION := $(BUILD_DIR)/.configuration

.DEFAULT_GOAL := all
.PHONY: all check clean FORCE

all: $(BUILD_DIR)/libdustlib.a

$(BUILD_DIR):
	mkdir -p $@

$(CONFIGURATION): FORCE | $(BUILD_DIR)
	$(file >$@.tmp,$(CC) | $(AR) | $(CPPFLAGS) | $(CFLAGS) | $(VALIDATION_CFLAGS) | $(ARITHMETIC) | $(LDFLAGS) | $(LDLIBS))
	@cmp -s $@.tmp $@ && rm -f $@.tmp || mv -f $@.tmp $@

$(BUILD_DIR)/dustlib.o: src/dustlib.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(CFLAGS) -std=c99 $(VALIDATION_CFLAGS) -c $< -o $@

$(BUILD_DIR)/legacy.o: src/legacy.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) $(LEGACY_CPPFLAGS) -Iinclude $(CFLAGS) -std=c99 $(LEGACY_CFLAGS) -c $< -o $@

$(BUILD_DIR)/libdustlib.a: $(BUILD_DIR)/dustlib.o $(BUILD_DIR)/legacy.o
	$(AR) rcs $@ $^

$(BUILD_DIR)/legacy_oracle.o: tests/legacy_oracle.c tests/legacy_oracle.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) $(LEGACY_CPPFLAGS) $(CFLAGS) -std=c99 $(LEGACY_CFLAGS) -c $< -o $@

$(BUILD_DIR)/test_dustlib: tests/test_dustlib.c tests/legacy_oracle.h include/dustlib.h $(BUILD_DIR)/legacy_oracle.o $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(CFLAGS) -std=c99 $(VALIDATION_CFLAGS) $(LDFLAGS) $< $(BUILD_DIR)/legacy_oracle.o $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

check: $(BUILD_DIR)/test_dustlib
	$(BUILD_DIR)/test_dustlib

clean:
	rm -f $(BUILD_DIR)/dustlib.o $(BUILD_DIR)/legacy.o $(BUILD_DIR)/legacy_oracle.o $(BUILD_DIR)/libdustlib.a $(BUILD_DIR)/test_dustlib $(CONFIGURATION)
