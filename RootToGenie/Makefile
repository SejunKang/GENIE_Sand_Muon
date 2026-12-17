CXX = g++
CXXFLAGS = -O2 `root-config --cflags` -I$(GENIE)/src -I$(GENIE_INSTALL)/include/GENIE
LDFLAGS = -L$(GENIE_INSTALL)/lib -L$(HOME)/lhapdf/lib
LDLIBS = -lGTlFlx -lGFwNtp -lGFwEG -lGFwGHEP -lGFwInt -lGFwAlg -lGFwUtl \
         -lGFwParDat -lGFwMsg -lGFwReg -lGFwNum -lGPhCmn \
         -lLHAPDF -llog4cpp `root-config --libs` -lEG

TARGET = convert
SRC = convert.cc

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SRC) $(LDFLAGS) $(LDLIBS)

clean:
	rm -f $(TARGET)
