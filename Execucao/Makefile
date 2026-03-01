

CC := g++-7
CCFLAGS := -std=c++14
INCLUDE := src
ROOT_FLAGS := $(shell echo $$(root-config --cflags --libs) )

#--- VPATH contains the search path for the src files !
VPATH = src:.
ODIR := bin

#--- Now find & list all cpp files on directories
SOURCES := $(wildcard src/*.cpp ./*.cpp)

#--- But object files should not have the full path of
#--- the SOURCES when we replace the .cpp by .o !
OBJECTS := $(notdir $(SOURCES:.cpp=.o))
OBJECTSWPATH := $(addprefix $(ODIR)/,$(OBJECTS))


#####################################################

all: bin/main

bin/main: $(OBJECTS)
	@echo $(OBJECTS)
	$(CC) -o $@ $(OBJECTSWPATH) -I $(INCLUDE) $(ROOT_FLAGS)

#--- Now every .cpp file can easily be found from VPATH !
%.o: %.cpp

	$(CC) $(CCFLAGS) -c $^ -I $(INCLUDE) $(ROOT_FLAGS) -o $(ODIR)/$@

clean:
	rm $(ODIR)/*.o $(ODIR)/main

exec:
	$(ODIR)/main

bin/main.exe: bin/main exec
