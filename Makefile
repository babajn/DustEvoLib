CC ?= cc
AR ?= ar
CFLAGS ?= -O2
BUILD_DIR ?= build

# Intel MPI wrappers advertise the underlying compiler through its macros.
COMPILER_VERSION := $(shell $(CC) --version | head -n 1)
INTEL_COMPILER := $(shell $(CC) -dM -E -x c /dev/null | grep -E '^#define __INTEL_(LLVM_)?COMPILER ')
ifneq ($(INTEL_COMPILER),)
override DUSTLIB_FP_FLAGS := -fp-model=strict -fno-lto
else
override DUSTLIB_FP_FLAGS := -fno-fast-math -ffp-contract=off -fno-lto
endif

# Both drivers can add flush-to-zero startup code when linking with -Ofast.
override DUSTLIB_CFLAGS := $(patsubst -Ofast,-O3,$(CFLAGS))

CONFIGURATION := $(BUILD_DIR)/.configuration

.DEFAULT_GOAL := all
.PHONY: all check clean FORCE

all: $(BUILD_DIR)/libdustlib.a

$(BUILD_DIR):
	mkdir -p $@

$(CONFIGURATION): FORCE | $(BUILD_DIR)
	$(file >$@.tmp,$(CC) | $(COMPILER_VERSION) | $(AR) | $(CPPFLAGS) | $(DUSTLIB_CFLAGS) | $(DUSTLIB_FP_FLAGS) | $(LDFLAGS) | $(LDLIBS))
	@cmp -s $@.tmp $@ && rm -f $@.tmp || mv -f $@.tmp $@

$(BUILD_DIR)/dustlib.o: src/dustlib.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/physics.o: src/physics.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/accretion.o: src/accretion.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/zhukovska2008.o: src/zhukovska2008.c src/dustlib_internal.h include/dustlib_zhukovska2008.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/zhukovska2008_agb.o: src/zhukovska2008_agb.c src/dustlib_internal.h include/dustlib_zhukovska2008.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/libdustlib.a: $(BUILD_DIR)/dustlib.o $(BUILD_DIR)/physics.o $(BUILD_DIR)/accretion.o \
	$(BUILD_DIR)/zhukovska2008.o $(BUILD_DIR)/zhukovska2008_agb.o
	rm -f $@.tmp
	$(AR) rcs $@.tmp $^
	mv -f $@.tmp $@

$(BUILD_DIR)/reference.o: tests/reference.c tests/reference.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/test_dustlib: tests/test_dustlib.c tests/reference.h include/dustlib.h $(BUILD_DIR)/reference.o $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(patsubst -Ofast,-O3,$(LDFLAGS)) $(DUSTLIB_FP_FLAGS) $< $(BUILD_DIR)/reference.o $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

$(BUILD_DIR)/test_zhukovska2008: tests/test_zhukovska2008.c include/dustlib_zhukovska2008.h include/dustlib.h $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(patsubst -Ofast,-O3,$(LDFLAGS)) $(DUSTLIB_FP_FLAGS) $< $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

check: $(BUILD_DIR)/test_dustlib $(BUILD_DIR)/test_zhukovska2008
	$(BUILD_DIR)/test_dustlib
	$(BUILD_DIR)/test_zhukovska2008

clean:
	rm -f $(BUILD_DIR)/dustlib.o $(BUILD_DIR)/physics.o $(BUILD_DIR)/accretion.o $(BUILD_DIR)/reference.o \
		$(BUILD_DIR)/zhukovska2008.o $(BUILD_DIR)/zhukovska2008_agb.o $(BUILD_DIR)/libdustlib.a \
		$(BUILD_DIR)/libdustlib.a.tmp $(BUILD_DIR)/test_dustlib $(BUILD_DIR)/test_zhukovska2008 $(CONFIGURATION)
