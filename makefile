CXX = g++
CXXFLAGS = -O3 -pg -mfpmath=sse -fstack-protector-all -g -W -Wall -Wextra -Wunused -Wcast-align -Werror -pedantic -pedantic-errors -Wfloat-equal -Wpointer-arith -Wformat-security -Wmissing-format-attribute -Wformat=1 -Wwrite-strings -Wcast-align -Wno-long-long -Woverloaded-virtual -Wnon-virtual-dtor -Wcast-qual -Wno-suggest-attribute=format
LDFLAGS = -lm -pthread

TARGET = a.out
SOURCES = main.cpp Discrepancy.cpp Rotation.cpp Amethods.cpp Multiplication.cpp Time.cpp reduce_sum.cpp thread.cpp
OBJECTS = $(SOURCES:.cpp=.o)
HEADERS = header.h

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJECTS) $(LDFLAGS)

# Универсальное правило для компиляции .cpp файлов в .o файлы
%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJECTS) $(TARGET)

rebuild: clean all

debug: CXXFLAGS += -DDEBUG
debug: rebuild


.PHONY: all clean rebuild run debug
