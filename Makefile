CWARN = -Wall -Wextra -Wshadow -Wformat-security -Wstrict-aliasing -Wdouble-promotion -Wfloat-conversion
CXXWARN = ${CWARN} -Wold-style-cast

ISRC = include/binom.cc \
       include/binom_detail.cc \
       include/fisher.cc \
       include/fisher_network.cc \
       include/hypergeom.cc \
       include/hypergeom_detail.cc \
       include/hypergeom_uniform.cc \
       include/nchypergeom_fisher.cc \
       include/pois.cc \
       include/plink2_base.cc \
       include/plink2_float.cc \
       include/plink2_highprec.cc \
       include/plink2_hwe.cc \
       include/plink2_ln.cc \
       include/special_func.cc

CCHDR = $(ISRC:.cc=.h)

OBJ = $(ISRC:.cc=.o)

CINCLUDE =
CXXINCLUDE =

CLEAN = *.o \
        include/*.o

BASEFLAGS=-ffp-contract=off
CFLAGS=-O2 -std=gnu99 ${BASEFLAGS} ${CWARN}
CXXFLAGS=-O2 -std=c++17 ${BASEFLAGS} ${CXXWARN}
LINKFLAGS=

UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
  CXXFLAGS+=-stdlib=libc++
endif

%.o: %.c
	gcc -c $(CFLAGS) -o $@ $<

%.o: %.cc $(CCHDR)
	g++ -c $(CXXFLAGS) -o $@ $<

all: binom_demo dbinom_demo fisher_demo hwe_demo

binom_demo: $(OBJ) binom_demo.o
	g++ $(OBJ) binom_demo.o -o binom_demo $(LINKFLAGS)

dbinom_demo: $(OBJ) dbinom_demo.o
	g++ $(OBJ) dbinom_demo.o -o dbinom_demo $(LINKFLAGS)

fisher_demo: $(OBJ) fisher_demo.o
	g++ $(OBJ) fisher_demo.o -o fisher_demo $(LINKFLAGS)

hwe_demo: $(OBJ) hwe_demo.o
	g++ $(OBJ) hwe_demo.o -o hwe_demo $(LINKFLAGS)

.PHONY: clean
clean:
	rm -f *.o
	rm -f include/*.o
	rm -f exactr/src/*.o
	rm -f exactr/src/*.a
	rm -f exactr/src/*.so
	rm -f binom_demo
	rm -f dbinom_demo
	rm -f fisher_demo
	rm -f hwe_demo
