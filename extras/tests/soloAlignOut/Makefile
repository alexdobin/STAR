CXX ?= g++
SOURCE = ../../../source
CORE = $(SOURCE)/SoloAlignRecord.cpp $(SOURCE)/SoloAlignEncode.cpp $(SOURCE)/SoloAlignFile.cpp
HEADERS = $(CORE:.cpp=.h)
ZSTD = $(SOURCE)/zstd/lib/libzstd.a

encodeTest: encodeTest.cpp $(CORE) $(HEADERS) $(ZSTD)
	$(CXX) -O2 -Wall -Wextra -std=c++11 -fopenmp -I$(SOURCE) -I$(SOURCE)/zstd/lib encodeTest.cpp $(CORE) $(ZSTD) -o $@

$(ZSTD): FORCE
	$(MAKE) -C $(SOURCE) zstd/lib/libzstd.a

.PHONY: clean FORCE
FORCE:
clean:
	rm -f encodeTest
