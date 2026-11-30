# CXXFLAGS = -Wall -Wextra -std=c++23 -O
# LINK.o = $(CXX) $(LDFLAGS) # This does the same a the line below
# LDLIBS = -lstdc++ -lm #L is for link
CXXFLAGS = -Wall -Wextra -std=c++23 -O
LINK.o = $(CXX) $(LDFLAGS) # This does the same a the line below
LDLIBS = -lstdc++ -lm -llapacke -llapack -lblas #L is for link

Out.txt : main
	./main > Out.txt 

# main : main.o Save_files.o 

# main.o : main.cpp Types.h Potential.h Save_files.h Fields.h

# Save_files : Save_files.o

# Save_files.o : Save_files.cpp Save_files.h Types.h

main : main.o Propagator_helper_functions.o Save_files.o Propagator_imaginarytime_propagator.o Propagator_realtime_propagator.o Volkov.o hf.o

main.o : main.cpp Fields.h Types.h Diagonalizer.h Potential.h Propagator.h Save_files.h hf.h Volkov.h

hf : hf.o

hf.o : hf.cc hf.h

Volkov : Volkov.o Save_files.o hf.o Propagator_realtime_propagator.o

Volkov.o : Volkov.cc Volkov.h Fields.h Types.h Save_files.h hf.h Propagator.h

Propagator_helper_functions : Propagator_helper_functions.o

Propagator_helper_functions.o : Propagator_helper_functions.cpp Types.h Propagator.h

Save_files : Save_files.o

Save_files.o : Save_files.cpp Save_files.h Types.h

Propagator_imaginarytime_propagator : Propagator_imaginarytime_propagator.o

Propagator_imaginarytime_propagator.o : Propagator_imaginarytime_propagator.cpp Propagator.h Types.h Save_files.h

Propagator_realtime_propagator : Propagator_realtime_propagator.o

Propagator_realtime_propagator.o : Propagator_realtime_propagator.cpp Propagator.h Types.h Save_files.h


.PHONY:clean 
clean: # Forces to remove the stuff listed
	$(RM) main main.o Out.txt *.o out* err *.svg *.log log.* *.Identifier

test:
	@echo CXX
	@echo $(CXX)
	@echo $(RM) 
