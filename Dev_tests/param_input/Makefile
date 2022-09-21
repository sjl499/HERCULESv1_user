#SJL: 9/22
#The make file for testing new parameter file read functions

#CFLAGS = -o3 -ansi -g -Wall -std=c++11 -I /Applications/C_libraries/boost_1_59_0
CFLAGS = -o3 -ansi -g -Wall -std=c++11 #-I /usr/local/opt/boost/include 
LIBS = -l stdc++ -lm 
CXX = g++
OBJECTS= test_parser.o parser.o

# These lines define what each file depends on, and how to make it
all: test_parser #clean #add clean if needed

test_parser: ${OBJECTS}
	$(CXX) $(CFLAGS) $(LIBS) ${OBJECTS} -o test_parser

%.o: %.cc
	$(CXX) $(CFLAGS) $< -c -o $@
%: %.cc Makefile
	$(CXX) $(CFLAGS) $(LIBS) $< -o $@


clean:
	rm *.o
	echo Clean done
