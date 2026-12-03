# SpitzGFF self-contained Makefile (MIT derivative of gpertea/gffread v0.12.9)
# Uses vendored ./gclib (pinned gpertea/gclib commit 35376c8f69889178306ce80d986a3cc09e726a22)
# and compiles crates/spitzgff-core (Rust staticlib linked via C-ABI FFI).

GCLDIR := ./gclib
SEARCHDIRS := -I. -I$(GCLDIR)

UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S),Darwin)
  CXX ?= c++
  LINKER ?= $(CXX)
  RUST_LIBS := -liconv -lpthread
else
  CXX ?= g++
  LINKER ?= $(CXX)
  RUST_LIBS := -lpthread -ldl -lm
endif

BASEFLAGS := -Wall -Wextra -std=c++11 $(SEARCHDIRS) -D_FILE_OFFSET_BITS=64 \
 -D_LARGEFILE_SOURCE -D_REENTRANT -fno-strict-aliasing \
 -fno-exceptions -fno-rtti

IS_CLANG := $(shell $(CXX) --version 2>&1 | grep -ci clang || true)
ifeq ($(IS_CLANG),0)
  GCCV8 := $(shell expr `$(CXX) -dumpversion | cut -f1 -d.` \>= 8 2>/dev/null || echo 0)
  ifeq ($(GCCV8),1)
    BASEFLAGS += -Wno-class-memaccess
  endif
else
  BASEFLAGS += -Wno-deprecated-declarations
endif

OPTFLAGS ?= -O3 -DNDEBUG
CXXFLAGS := $(OPTFLAGS) $(BASEFLAGS) $(EXTRA_CXXFLAGS)
LDFLAGS ?=

CARGO ?= cargo
SPITZGFF_CRATE_DIR := crates/spitzgff-core
SPITZGFF_TARGET_DIR := $(if $(CARGO_TARGET_DIR),$(CARGO_TARGET_DIR),$(SPITZGFF_CRATE_DIR)/target)
SPITZGFF_CORE_LIB := $(SPITZGFF_TARGET_DIR)/release/libspitzgff_core.a

RUST_SRCS := $(SPITZGFF_CRATE_DIR)/Cargo.toml $(wildcard $(SPITZGFF_CRATE_DIR)/src/*.rs)

GCL_OBJS := $(GCLDIR)/GBase.o $(GCLDIR)/GArgs.o $(GCLDIR)/GFaSeqGet.o \
 $(GCLDIR)/gdna.o $(GCLDIR)/codons.o $(GCLDIR)/gff.o $(GCLDIR)/GStr.o \
 $(GCLDIR)/GFastaIndex.o

COMMON_OBJS := $(GCL_OBJS) gff_utils.o

.PHONY: all release spitzgff stock-gffread rust-core rust-test test clean

all: release

release: spitzgff

rust-core: $(SPITZGFF_CORE_LIB)

$(SPITZGFF_CORE_LIB): $(RUST_SRCS)
	$(CARGO) build --release --manifest-path $(SPITZGFF_CRATE_DIR)/Cargo.toml

rust-test:
	$(CARGO) test --release --manifest-path $(SPITZGFF_CRATE_DIR)/Cargo.toml

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

gffread_spitz.o: gffread.cpp gff_utils.h $(GCLDIR)/GBase.h $(GCLDIR)/gff.h
	$(CXX) $(CXXFLAGS) -DSPITZGFF_USE_RUST -c gffread.cpp -o $@

gffread_stock.o: gffread.cpp gff_utils.h $(GCLDIR)/GBase.h $(GCLDIR)/gff.h
	$(CXX) $(CXXFLAGS) -c gffread.cpp -o $@

$(GCL_OBJS): $(GCLDIR)/GBase.h $(GCLDIR)/gff.h
gff_utils.o: gff_utils.h $(GCLDIR)/gff.h
$(GCLDIR)/gff.o: $(GCLDIR)/gff.h $(GCLDIR)/GFaSeqGet.h $(GCLDIR)/GList.hh
$(GCLDIR)/GFaSeqGet.o: $(GCLDIR)/GFaSeqGet.h

spitzgff: $(COMMON_OBJS) gffread_spitz.o $(SPITZGFF_CORE_LIB)
	$(LINKER) $(LDFLAGS) -o $@ $(COMMON_OBJS) gffread_spitz.o $(SPITZGFF_CORE_LIB) $(RUST_LIBS)

stock-gffread: $(COMMON_OBJS) gffread_stock.o
	$(LINKER) $(LDFLAGS) -o $@ $(COMMON_OBJS) gffread_stock.o

test: spitzgff rust-test
	python3 tests/ci_spitzgff_parity.py --spitzgff ./spitzgff --baseline ./stock-gffread

clean:
	$(RM) spitzgff stock-gffread gffread gffread.o gffread_spitz.o gffread_stock.o $(COMMON_OBJS) core.*
	$(RM) -rf $(SPITZGFF_CRATE_DIR)/target
