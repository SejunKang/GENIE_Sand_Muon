#!/bin/bash

#This code is for patching GENIE into PYTHIA8 mode from PYTHIA6 mode

CONFIG="${GENIE}/config"

sed -i 's/genie::Pythia6Hadro2019/genie::Pythia8Hadro2019/g' \
    "$CONFIG/AGKY2019.xml"

sed -i 's/genie::Pythia6Decayer2023/genie::Pythia8Decayer2023/g' \
    "$CONFIG/AGKYLowW2019.xml" \
    "$CONFIG/UnstableParticleDecayer.xml"

sed -i 's/genie::AGCharmPythia6Hadro2023/genie::AGCharmPythia8Hadro2023/g' \
    "$CONFIG/DISHadronicSystemGenerator.xml"

sed -i 's/genie::LeptoHadPythia6/genie::LeptoHadPythia8/g' \
    "$CONFIG/HEDISGenerator.xml"

sed -i 's/genie::GLRESWdecPythia6/genie::GLRESWdecPythia8/g' \
    "$CONFIG/GLRESGenerator.xml"

sed -i 's/genie::PhotonCOHWdecPythia6/genie::PhotonCOHWdecPythia8/g' \
    "$CONFIG/PhotonCOHGenerator.xml"

sed -i 's/genie::PhotonRESWdecPythia6/genie::PhotonRESWdecPythia8/g' \
    "$CONFIG/PhotonRESGenerator.xml"

mkdir -p $GENIE/config_bak_files
find $GENIE/config/ -name "*.bak" -exec mv {} $GENIE/config_bak_files/ \;

echo "GENIE config patched for Pythia8"

#To recover from patch

#cp $GENIE/config_bak_files/*.bak $GENIE/config/
#cd $GENIE/config
#for f in *.bak; do mv "$f" "${f%.bak}"; done
