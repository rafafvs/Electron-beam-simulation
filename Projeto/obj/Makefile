

CC := g++-7
CCFLAGS := -std=c++14
INCLUDE := ../src
ROOT_FLAGS := $(shell echo $$(root-config --cflags --libs) )

#--- VPATH contains the search path for the src files !
VPATH = ../src:../main

#--- Now find & list all cpp files on directories
SOURCES := $(wildcard ../src/*.cpp ../main/*.cpp)

#--- But object files should not have the full path of
#--- the SOURCES when we replace the .cpp by .o !
OBJECTS := $(notdir $(SOURCES:.cpp=.o))


#####################################################

all: ../bin/main

../bin/main: $(OBJECTS)
	@echo $(OBJECTS)
	$(CC) -o $@ $^ -I $(INCLUDE) $(ROOT_FLAGS)

#--- Now every .cpp file can easily be found from VPATH !
%.o: %.cpp
	$(CC) $(CCFLAGS) -c $^ -I $(INCLUDE) $(ROOT_FLAGS)

clean:
	rm *.o ../bin/main
