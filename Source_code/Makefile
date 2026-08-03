#SJL: 10/15
#The make file for the HERCULES code using gnu compilers

#CFLAGS = -O3 -ansi -g -Wall -std=c++14 -I /Applications/C_libraries/boost_1_59_0
BOOST_VERSION_REQUIRED = 109000
BOOST_LIB_VERSION_REQUIRED = 1_90
BOOST_ROOT ?=
CONDA_BOOST_VERSION := $(shell awk '/\#define BOOST_VERSION / {print $$3}' "$(CONDA_PREFIX)/include/boost/version.hpp" 2>/dev/null)
HOMEBREW_BOOST_VERSION := $(shell awk '/\#define BOOST_VERSION / {print $$3}' "/opt/homebrew/include/boost/version.hpp" 2>/dev/null)
USRLOCAL_BOOST_VERSION := $(shell awk '/\#define BOOST_VERSION / {print $$3}' "/usr/local/opt/boost/include/boost/version.hpp" 2>/dev/null)

ifneq ($(BOOST_ROOT),)
BOOST_INCLUDE ?= $(BOOST_ROOT)/include
else ifeq ($(CONDA_BOOST_VERSION),$(BOOST_VERSION_REQUIRED))
BOOST_INCLUDE ?= $(CONDA_PREFIX)/include
else ifeq ($(HOMEBREW_BOOST_VERSION),$(BOOST_VERSION_REQUIRED))
BOOST_INCLUDE ?= /opt/homebrew/include
else ifeq ($(USRLOCAL_BOOST_VERSION),$(BOOST_VERSION_REQUIRED))
BOOST_INCLUDE ?= /usr/local/opt/boost/include
else ifneq ($(CONDA_PREFIX),)
BOOST_INCLUDE ?= $(CONDA_PREFIX)/include
else
BOOST_INCLUDE ?= /opt/homebrew/include
endif

CFLAGS = -O3 -ansi -g -Wall -Werror=implicit-fallthrough -std=c++14 -I $(BOOST_INCLUDE)
ASAN_CFLAGS = -O1 -ansi -g -Wall -Werror=implicit-fallthrough -std=c++14 -I $(BOOST_INCLUDE) -fsanitize=address -fno-omit-frame-pointer
LIBS = -l stdc++ -lm
ifeq ($(origin CXX),default)
CXX = g++
endif
OBJECTS= hercules.o initialisation.o EOS_functions.o thermo_profile_functions.o vector_operators.o planet_functions.o concentric_layer_functions.o general_functions.o iterate.o parameters_functions.o io_routines.o parser.o
DEPFILES= $(OBJECTS:.o=.d)
TEST_OBJECTS= $(filter-out hercules.o,$(OBJECTS))
SOURCES= $(OBJECTS:.o=.cc)
PROFILE_EXECUTABLE= /tmp/hercules_profile
PROFILE_OBJECT= /tmp/hercules_profiler.o

ifeq ($(shell uname -s),Darwin)
PROFILE_LIBS= $(LIBS)
else
PROFILE_LIBS= $(LIBS) -ldl
endif

# These lines define what each file depends on, and how to make it
all: hercules #clean #add clean if needed

hercules: ${OBJECTS} | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ${OBJECTS} -o hercules

test-eos: EOS_functions.o vector_operators.o | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_eos_interpolation.cc EOS_functions.o vector_operators.o -o /tmp/hercules_test_eos
	/tmp/hercules_test_eos

test-thermo-profile: thermo_profile_functions.o vector_operators.o | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_thermo_profile.cc thermo_profile_functions.o vector_operators.o -o /tmp/hercules_test_thermo_profile
	/tmp/hercules_test_thermo_profile

test-cumulative-interpolation: general_functions.o | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_cumulative_interpolation.cc general_functions.o -o /tmp/hercules_test_cumulative_interpolation
	/tmp/hercules_test_cumulative_interpolation

test-linear-interpolation: general_functions.o | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_linear_interpolation.cc general_functions.o -o /tmp/hercules_test_linear_interpolation
	/tmp/hercules_test_linear_interpolation

test-pbar-recurrence: concentric_layer_functions.o general_functions.o | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_pbar_recurrence.cc concentric_layer_functions.o general_functions.o -o /tmp/hercules_test_pbar_recurrence
	/tmp/hercules_test_pbar_recurrence

test-angular-momentum: $(TEST_OBJECTS) | check_boost
	$(CXX) $(CFLAGS) $(LIBS) ../Tests/test_planet_angular_momentum.cc $(TEST_OBJECTS) -o /tmp/hercules_test_angular_momentum
	/tmp/hercules_test_angular_momentum

asan: | check_boost
	$(CXX) $(ASAN_CFLAGS) $(SOURCES) $(LIBS) -o /tmp/hercules_asan

profile: $(SOURCES) profiler.cc | check_boost
	$(CXX) $(CFLAGS) -c profiler.cc -o $(PROFILE_OBJECT)
	$(CXX) $(CFLAGS) -finstrument-functions-after-inlining $(SOURCES) $(PROFILE_OBJECT) $(PROFILE_LIBS) -o $(PROFILE_EXECUTABLE)

%.o: %.cc | check_boost
	$(CXX) $(CFLAGS) -MMD -MP $< -c -o $@
%: %.cc Makefile | check_boost
	$(CXX) $(CFLAGS) $(LIBS) $< -o $@

-include $(DEPFILES)

.PHONY: all asan check_boost clean profile test-eos test-thermo-profile test-cumulative-interpolation test-linear-interpolation test-pbar-recurrence test-angular-momentum

check_boost:
	@test -f "$(BOOST_INCLUDE)/boost/version.hpp" || (echo "Error: boost/version.hpp not found in $(BOOST_INCLUDE). Set BOOST_ROOT or BOOST_INCLUDE to a Boost 1.90 installation." >&2; exit 1)
	@version=$$(awk '/#define BOOST_VERSION / {print $$3}' "$(BOOST_INCLUDE)/boost/version.hpp"); \
	libversion=$$(awk '/#define BOOST_LIB_VERSION / {gsub(/"/, "", $$3); print $$3}' "$(BOOST_INCLUDE)/boost/version.hpp"); \
	if [ "$$version" != "$(BOOST_VERSION_REQUIRED)" ] || [ "$$libversion" != "$(BOOST_LIB_VERSION_REQUIRED)" ]; then \
		echo "Error: HERCULES requires Boost $(BOOST_LIB_VERSION_REQUIRED) (BOOST_VERSION $(BOOST_VERSION_REQUIRED)); found BOOST_VERSION $$version and BOOST_LIB_VERSION $$libversion in $(BOOST_INCLUDE)/boost/version.hpp." >&2; \
		exit 1; \
	fi

clean:
	rm -f *.o *.d
	echo Clean done
