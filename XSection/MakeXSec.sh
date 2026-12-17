#!/bin/bash

#--------------------------------------------------------
#Options:
#-p: neutrino PDG codes
#-f: input GDML geometry
#-e: maximum neutrino energy
#-n: number of spline nodes to calculate
#-o: output spline XML file
#tune: GENIE physics option
#--------------------------------------------------------

gmkspl \
  -p 12,-12,14,-14,16,-16 \
  -f /home/sejunkang/nuSim/SandVolume.gdml \
  -e 12 \
  -n 15 \
  --event-generator-list Default \
  -o spline.xml \
  --tune G18_10a_02_11a
