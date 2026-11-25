CXX = g++
CXXFLAGS = -O3 -std=c++17 -pthread -march=native -ffast-math

LDFLAGS = -lm

TARGET = crane
LIB = libcrane.so
SRC = crane.cpp
HDR = crane.h

all: $(TARGET) $(LIB)

$(TARGET): $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SRC) $(LDFLAGS)

# Same source, without the command-line program; exports the C API in crane.h.
$(LIB): $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -fPIC -shared -fvisibility=hidden -DCRANE_LIBRARY -o $(LIB) $(SRC) $(LDFLAGS)

clean:
	rm -f $(TARGET) $(LIB)

.PHONY: all clean
