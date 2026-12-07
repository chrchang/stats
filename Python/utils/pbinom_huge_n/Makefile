# Builds pbinom_huge_n_ref against the library sources in ../../../include.
# MPFR/GMP are expected under /opt/homebrew by default; override with e.g.
#   make MPFR_PREFIX=/usr/local
CXX ?= clang++
MPFR_PREFIX ?= /opt/homebrew
ROOT := ../../..
CXXFLAGS := -O2 -std=c++17 -ffp-contract=off -w
LIB_SRCS := binom binom_detail special_func plink2_highprec plink2_float plink2_base plink2_ln
LIB_OBJS := $(addprefix obj/,$(addsuffix .o,$(LIB_SRCS)))

pbinom_huge_n_ref: pbinom_huge_n_ref.cc $(LIB_OBJS)
	$(CXX) $(CXXFLAGS) -I$(ROOT) -I$(MPFR_PREFIX)/include $< $(LIB_OBJS) -L$(MPFR_PREFIX)/lib -lmpfr -lgmp -o $@

obj/%.o: $(ROOT)/include/%.cc $(wildcard $(ROOT)/include/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -I$(ROOT) -c $< -o $@

clean:
	rm -rf obj pbinom_huge_n_ref

.PHONY: clean
