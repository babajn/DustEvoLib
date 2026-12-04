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
DUSTLIB_OBJECTS := $(addprefix $(BUILD_DIR)/,dustlib.o elemental_physics.o elemental_accretion.o \
	species_zhukovska.o species_zhukovska_agb.o stellar_yields.o)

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

$(BUILD_DIR)/elemental_physics.o: src/elemental_physics.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/elemental_accretion.o: src/elemental_accretion.c src/dustlib_internal.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/species_zhukovska.o: src/species_zhukovska.c src/dustlib_internal.h include/dustlib_species.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/species_zhukovska_agb.o: src/species_zhukovska_agb.c src/dustlib_internal.h include/dustlib_species.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/stellar_yields.o: src/stellar_yields.c include/dustlib_stellar_yields.h include/dustlib.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/libdustlib.a: $(DUSTLIB_OBJECTS)
	rm -f $@.tmp
	$(AR) rcs $@.tmp $^
	mv -f $@.tmp $@

$(BUILD_DIR)/reference.o: tests/reference.c tests/reference.h Makefile $(CONFIGURATION)
	$(CC) $(CPPFLAGS) $(DUSTLIB_CFLAGS) -std=c99 $(DUSTLIB_FP_FLAGS) -c $< -o $@

$(BUILD_DIR)/test_dustlib: tests/test_dustlib.c tests/reference.h include/dustlib.h $(BUILD_DIR)/reference.o $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(patsubst -Ofast,-O3,$(LDFLAGS)) $(DUSTLIB_FP_FLAGS) $< $(BUILD_DIR)/reference.o $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

$(BUILD_DIR)/test_zhukovska2008: tests/test_zhukovska2008.c include/dustlib_species.h include/dustlib.h $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(patsubst -Ofast,-O3,$(LDFLAGS)) $(DUSTLIB_FP_FLAGS) $< $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

$(BUILD_DIR)/test_stellar_yields: tests/test_stellar_yields.c include/dustlib_stellar_yields.h include/dustlib.h $(BUILD_DIR)/libdustlib.a
	$(CC) $(CPPFLAGS) -Iinclude $(DUSTLIB_CFLAGS) -std=c99 $(patsubst -Ofast,-O3,$(LDFLAGS)) $(DUSTLIB_FP_FLAGS) $< $(BUILD_DIR)/libdustlib.a -lm $(LDLIBS) -o $@

check: $(BUILD_DIR)/test_dustlib $(BUILD_DIR)/test_zhukovska2008 $(BUILD_DIR)/test_stellar_yields
	$(BUILD_DIR)/test_dustlib
	$(BUILD_DIR)/test_zhukovska2008
	$(BUILD_DIR)/test_stellar_yields

clean:
	rm -f $(DUSTLIB_OBJECTS) $(BUILD_DIR)/reference.o $(BUILD_DIR)/libdustlib.a \
		$(BUILD_DIR)/libdustlib.a.tmp $(BUILD_DIR)/test_dustlib $(BUILD_DIR)/test_zhukovska2008 \
		$(BUILD_DIR)/test_stellar_yields $(CONFIGURATION)
	# Also remove objects left by builds before the source rename.
	rm -f $(addprefix $(BUILD_DIR)/,physics.o accretion.o zhukovska2008.o zhukovska2008_agb.o)
