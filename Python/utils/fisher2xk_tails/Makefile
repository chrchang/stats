# Builds the Fisher 2x3 check program two ways:
#   fisher23_check        library defaults
#   fisher23_check_sum    tail expansion disabled (summation only)
ROOT = ../../..
INC = $(ROOT)/include
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -I$(INC)
LIBSRC = $(filter-out $(INC)/fisher.cc,$(wildcard $(INC)/*.cc))
LIBOBJ = $(patsubst $(INC)/%.cc,obj/%.o,$(LIBSRC))

all: fisher23_check fisher23_check_sum

obj/%.o: $(INC)/%.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -c $< -o $@

obj/fisher_default.o: $(INC)/fisher.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -c $< -o $@
obj/fisher_sum.o: $(INC)/fisher.cc $(wildcard $(INC)/*.h)
	@mkdir -p obj
	$(CXX) $(CXXFLAGS) -DFISHER2XK_TAIL_SUM_STEP_NS=0 -c $< -o $@

fisher23_check: fisher23_check.cc obj/fisher_default.o $(LIBOBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@
fisher23_check_sum: fisher23_check.cc obj/fisher_sum.o $(LIBOBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@

clean:
	rm -rf obj fisher23_check fisher23_check_sum
