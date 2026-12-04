# ===========================================================================
#  Makefile iSS                                    Chun Shen Mar. 19, 2013
# ===========================================================================
##
##  Environments :	MAIN	= 	main sourcefile	
##
##  Usage : 	(g)make	[all]		compile the whole project		
##			install	make all and copy binary to $INSTPATH
##			clean		remove objectfiles in obj_$TYPE 
##			distclean	remove all objectsfiles and binaries
##  

# Use the newest versioned GNU g++ (g++-N) on the PATH, else plain g++.
# On macOS, plain g++ is Apple clang, which does not support -fopenmp,
# so install GCC (e.g. via Homebrew). Override with: make CC=<compiler>
CC := $(shell for v in $$(seq 30 -1 9); do \
          command -v g++-$$v >/dev/null 2>&1 && { echo g++-$$v; exit 0; }; \
      done; echo g++)
CFLAGS := -g -O3 $(shell gsl-config --cflags) -fopenmp

RM		=	rm -f
O               =       .o
LDFLAGS         =       $(CFLAGS) $(shell gsl-config --libs)
SYSTEMFILES     =       $(SRCGNU)

# --------------- Files involved ------------------

ifeq "$(MAIN)" ""
MAIN		=	HadronResonanceGas.e
endif

SRC		=	main.cpp particle.cpp particleList.cpp Chemical_potential.cpp Table2D.cpp Arsenal.cpp \
			HRGThermo.cpp DeltafCoefficients.cpp \

INC		= 	particle.h Stopwatch.h particleList.h Chemical_potential.h Table2D.h Arsenal.h \
			HRGThermo.h DeltafCoefficients.h \

# -------------------------------------------------

OBJDIR		=	obj
SRCFILES 	= 	$(SRC) $(INC) GNUmakefile
OBJECTS		=	$(addprefix $(OBJDIR)/, $(addsuffix $O, \
			$(basename $(SRC))))
TARGET		=	$(MAIN)
INSTPATH	=	../

# --------------- Pattern rules -------------------

$(OBJDIR)/%.o: %.cpp
	$(CC) $(CFLAGS) -c $< -o $@


# -------------------------------------------------

.PHONY:		all mkobjdir clean distclean install

all:		mkobjdir $(TARGET)

help:
		@grep '^##' GNUmakefile

mkobjdir:	
		-@mkdir -p $(OBJDIR)

$(TARGET):	$(OBJECTS)	
		$(CC) $(OBJECTS) $(LDFLAGS) -o $(TARGET)
#		strip $(TARGET)

clean:		
		-rm $(OBJECTS)

distclean:	
		-rm $(TARGET)
		-rm -r obj

install:	$(TARGET)
		cp $(TARGET) $(INSTPATH)

# --------------- Dependencies -------------------
$(OBJDIR)/main.o : Stopwatch.h
