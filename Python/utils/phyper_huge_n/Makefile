# Builds phyper_huge_n_check against the library sources in ../../../include.
CXX ?= clang++
ROOT := ../../..
CXXFLAGS := -O2 -std=c++17 -ffp-contract=off -w
LIB_SRCS := hypergeom hypergeom_detail hypergeom_uniform binom binom_detail special_func plink2_highprec plink2_float plink2_base plink2_ln
LIB_OBJS := $(addprefix obj/,$(addsuffix .o,$(LIB_SRCS)))

phyper_huge_n_check: phyper_huge_n_check.cc $(LIB_OBJS)
	$(CXX) $(CXXFLAGS) -I$(ROOT) $< $(LIB_OBJS) -o $@

obj/%.o: $(ROOT)/include/%.cc $(wildcard $(ROOT)/include/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -I$(ROOT) -c $< -o $@

clean:
	rm -rf obj phyper_huge_n_check

.PHONY: clean
