#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH3F.h"
#include "TPolyLine3D.h"
#include "TPolyMarker3D.h"
#include "TGeoBBox.h"
#include "TGeoVolume.h"
#include <cmath>
#include "HTMLConverter.hh"

void DrawTrack(int nTracks = 40, int nPoints = 10, double range = 300.) {
    TFile *file = new TFile("flux.root");
    TTree *tree = (TTree*) file->Get("tree");

    int pdg;
    double x, y, z, px, py, pz;

    tree -> SetBranchAddress("pdg", &pdg);
    tree -> SetBranchAddress("x", &x);
    tree -> SetBranchAddress("y", &y);
    tree -> SetBranchAddress("z", &z);
    tree -> SetBranchAddress("px", &px);
    tree -> SetBranchAddress("py", &py);
    tree -> SetBranchAddress("pz", &pz);

    std::vector<TObject*> objs;

    int drawn = 0;
    for (Long64_t i = 0; i < tree -> GetEntries(); i++) {
        tree -> GetEntry(i);
        if (pdg != 14) continue;

        double p = std::sqrt(px*px + py*py + pz*pz);
        if (p <= 1e-10) continue;

        double px_norm = px/p;
        double py_norm = py/p;
        double pz_norm = pz/p;

        TPolyLine3D* line = new TPolyLine3D(10);
        TPolyMarker3D* marker = new TPolyMarker3D(10);

        for (int t = 0; t < nPoints; t++) {
            double s = t *range/(nPoints - 1);
            double xx = (x + px_norm*s)*100.0;
            double yy = (y + py_norm*s)*100.0;
            double zz = (z + pz_norm*s)*100.0;
            line -> SetPoint(t, xx, yy, zz);
            marker -> SetPoint(t, xx, yy, zz);
        }

        line -> SetLineColor(kBlue);
        line -> SetLineWidth(1);

        marker -> SetMarkerStyle(20);
        marker -> SetMarkerSize(0.5);
        marker -> SetMarkerColor(kYellow);

        objs.push_back(line);
        objs.push_back(marker);

        drawn++;
        if (drawn >= nTracks) break;
    }
    HTMLConverter(objs, "../SandVolume.gdml");
}