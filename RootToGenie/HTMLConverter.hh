#pragma once

#include "TBufferJSON.h"
#include "TGeoManager.h"
#include "TGeoVolume.h"
#include "TList.h"
#include "TObject.h"
#include "TString.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>

inline void HTMLConverter(
    const std::vector<TObject*>& objects,
    const char* gdmlFile,
    const char* outFile = "tracks.html")
{
    //Import GDML
    TGeoManager* geom = TGeoManager::Import(gdmlFile);
    if (!geom) {
        std::cerr << "Failed to import GDML" << std::endl;
        return;
    }

    TGeoVolume* top = geom -> GetTopVolume();
    if (!top) return;

    TObjArray* vols = geom -> GetListOfVolumes();
    int nVols = vols -> GetEntries();

    std::cout << "[GDML] Total volumes: "
              << nVols << std::endl;

    for (int i = 0; i < nVols; ++i) {
        auto* v = (TGeoVolume*)vols -> At(i);
        if (!v) continue;

        v -> SetVisibility(kTRUE);
        v -> SetVisDaughters(kTRUE);
    }

    //Hide World volume
    geom -> SetTopVisible(kFALSE);

    //Serialize entire geometry
    TString geomJson = TBufferJSON::ToJSON(geom);

    //Listing tracks
    TList drawList;
    for (auto* obj : objects) {
        if (obj) drawList.Add(obj);
    }

    TString tracksJson = TBufferJSON::ToJSON(&drawList);

    //Generate HTML
    std::ofstream out(outFile);

    out << R"(<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <title>Geant4 Track Visualization</title>
    <script src="https://root.cern/js/7.7.0/build/jsroot.js"></script>
</head>

<body style="margin:0; overflow:hidden; background:#1e1e1e;">
    <div id="drawing" style="width:100vw; height:100vh;"></div>

    <script>
        (async function() {
            const geomObj = JSROOT.parse()" << geomJson << R"();
            const tracksObj = JSROOT.parse()" << tracksJson << R"();

            console.log("Geometry:", geomObj);
            console.log("Tracks:", tracksObj);

            const painter = await JSROOT.draw('drawing', geomObj, 'all;wireframe');

            console.log("Geometry painter:", painter);
            if (painter._scene) {
                painter._scene.background.set(0x000000);
            }

            if (tracksObj && tracksObj.arr) {
                await painter.drawExtras(
                    tracksObj, 'Tracks', true
                );
            }

        })().catch(console.error);
    </script>
</body>
</html>)";

    out.close();

    std::cout << "[HTML] Saved to "
              << outFile << std::endl;
}