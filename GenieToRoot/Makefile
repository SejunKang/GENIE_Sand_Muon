XML2_FLAGS = `xml2-config --cflags --libs`

recreate: recreate.cc
	g++ -g -o recreate recreate.cc `root-config --cflags --libs` -I$(GENIE)/src -L$(GENIE)/lib -lGFwNtp -lGFwEG -lGFwGHEP -lGFwInt -lGFwParDat -lGFwAlg -lGFwReg -lGFwUtl -lGFwNum -lGFwMsg $(XML2_FLAGS) -lEG 

clean:
	rm -f recreate
