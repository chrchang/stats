# Builds the Fisher22TwoSidedP() check program three ways:
#   fisher22_uniform_check        library defaults
#   fisher22_uniform_check_sum    expansion disabled (summation only)
#   fisher22_uniform_check_exp    expansion whenever it is accurate
ROOT = ../../..
INC = $(ROOT)/include
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -I$(INC)
LIBSRC = $(filter-out $(INC)/fisher.cc,$(wildcard $(INC)/*.cc))
LIBOBJ = $(patsubst $(INC)/%.cc,obj/%.o,$(LIBSRC))

all: fisher22_uniform_check fisher22_uniform_check_sum fisher22_uniform_check_exp

obj/%.o: $(INC)/%.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -c $< -o $@

obj/fisher_default.o: $(INC)/fisher.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -c $< -o $@
obj/fisher_sum.o: $(INC)/fisher.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -DFISHER22_SUM_STEP_NS=1e-300 -DFISHER22_SUM_SEARCH_NS=0 -DFISHER22_SUM_SEARCH_TDR_NS=0 -c $< -o $@
obj/fisher_exp.o: $(INC)/fisher.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -DFISHER22_SUM_STEP_NS=1e300 -c $< -o $@

fisher22_uniform_check: fisher22_uniform_check.cc obj/fisher_default.o $(LIBOBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@
fisher22_uniform_check_sum: fisher22_uniform_check.cc obj/fisher_sum.o $(LIBOBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@
fisher22_uniform_check_exp: fisher22_uniform_check.cc obj/fisher_exp.o $(LIBOBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@

clean:
	rm -rf obj fisher22_uniform_check fisher22_uniform_check_sum fisher22_uniform_check_exp
