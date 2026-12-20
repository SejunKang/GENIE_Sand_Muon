//===========================================================================
//This code converts arbitrary ROOT file into 
//format that GENIE can read.
//Usage: Make an executable file 'convert' by typing 'make' in the terminal
//and convert your ROOT file using ./convert input.root type
//===========================================================================

#include <iostream>
#include "/home/sejunkang/root/include/TFile.h"
#include "/home/sejunkang/root/include/TTree.h"

//GENIE Header
#include "/home/sejunkang/genie/src/Tools/Flux/GSimpleNtpFlux.h"

using namespace genie;
using namespace genie::flux;

int main(int argc, char** argv) {
    //Error message if not enough inputs are provided
    if (argc < 3) {
        std::cout << "Usage: ./convert <input.root> <type>" << std::endl;
        return 1;
    }

    char* input = argv[1];
    char* type = argv[2];

    if ((std::string) type != "total" && (std::string) type != "target" && (std::string) type != "dump") {
        std::cout << "Options: total, target, dump" << std::endl;
        return 1;
    }

    TFile *file = TFile::Open(input, "READ");
    TTree *tree = (TTree*) (file -> Get("tree"));
    TTree *events = (TTree*) (file -> Get("events"));

    int pdg;
    char creVol[256];
    double px;
    double py;
    double pz;
    double E;
    double x;
    double y;
    double z;
    double t;
    int pot;

    tree -> SetBranchAddress("pdg", &pdg);
    tree -> SetBranchAddress("creVol", creVol);
    tree -> SetBranchAddress("px", &px);
    tree -> SetBranchAddress("py", &py);
    tree -> SetBranchAddress("pz", &pz);
    tree -> SetBranchAddress("E",  &E);
    tree -> SetBranchAddress("x", &x);
    tree -> SetBranchAddress("y", &y);
    tree -> SetBranchAddress("z", &z);
    tree -> SetBranchAddress("t", &t);
    events -> SetBranchAddress("pot", &pot);

    TFile *outfile = TFile::Open(Form("../gsimple_%s.root", type), "RECREATE");
    TTree *flux = new TTree("flux", "GENIE simple flux");
    TTree *meta = new TTree("meta", "GENIE meta data");

    GSimpleNtpEntry *entry = new GSimpleNtpEntry;
    GSimpleNtpMeta *meta_entry = new GSimpleNtpMeta;

    flux -> Branch("entry", &entry);
    meta -> Branch("meta", &meta_entry);

    //Fill flux
    Long64_t entNum = tree -> GetEntries();
    for (Long64_t i = 0; i < entNum; i++) {
        tree -> GetEntry(i);
        entry -> Reset();
	    if ((std::string) type == "total") {
            //Weight set to 1
            entry -> wgt = 1.0;

            //Position (m)
            entry -> vtxx = x;
            entry -> vtxy = y;
            entry -> vtxz = z;

            //Time (ns -> s)
            entry -> vtxt = t * 1e-9;

            //Decay point (origin)
        	entry -> dist = 0.0;

        	//4-Vector (GeV)
        	entry -> px = px;
        	entry -> py = py;
        	entry -> pz = pz;
        	entry -> E = E;

        	//PDG code
        	entry -> pdg = pdg;

        	//Not using metakey
        	entry -> metakey = 0;

        	flux -> Fill();
        }

        if ((std::string) type == "target") {
            if (creVol && (std::string) creVol == "GraphiteLog") {
                //Weight set to 1
                entry -> wgt = 1.0;

                //Position (m)
                entry -> vtxx = x;
                entry -> vtxy = y;
                entry -> vtxz = z;

                //Time (ns -> s)
                entry -> vtxt = t * 1e-9;

                //Decay point (origin)
        	    entry -> dist = 0.0;

        	    //4-Vector (GeV)
        	    entry -> px = px;
        	    entry -> py = py;
        	    entry -> pz = pz;
        	    entry -> E = E;

        	    //PDG code
        	    entry -> pdg = pdg;

        	    //Not using metakey
        	    entry -> metakey = 0;

        	    flux -> Fill();
            }
        }

        if ((std::string) type == "dump") {
            if (creVol && (std::string) creVol == "DumpLog") {
                //Weight set to 1
                entry -> wgt = 1.0;

                //Position (m)
                entry -> vtxx = x;
                entry -> vtxy = y;
                entry -> vtxz = z;

                //Time (ns -> s)
                entry -> vtxt = t * 1e-9;

                //Decay point (origin)
        	    entry -> dist = 0.0;

        	    //4-Vector (GeV)
        	    entry -> px = px;
        	    entry -> py = py;
        	    entry -> pz = pz;
        	    entry -> E = E;

        	    //PDG code
        	    entry -> pdg = pdg;

        	    //Not using metakey
        	    entry -> metakey = 0;

        	    flux -> Fill();
            }
        }
	}

    Long64_t POT = 0;
    for (int i = 0; i < events -> GetEntries(); i++) {
        events -> GetEntry(i);
        POT += pot;
    }

    //Fill meta
    meta_entry -> Reset();

    //Maximum energy
    double max_E = tree -> GetMaximum("E");
    meta_entry -> maxEnergy = max_E;

    //Number of Proton collisions
    meta_entry -> protons = POT;

    //PDG codes
    meta_entry -> pdglist.push_back(12);
    meta_entry -> pdglist.push_back(-12);
    meta_entry -> pdglist.push_back(14);
    meta_entry -> pdglist.push_back(-14);
    meta_entry -> pdglist.push_back(16);
    meta_entry -> pdglist.push_back(-16);

    //Flux window size (This is adjusted for sand pile simulation)
    //Base: left-bottom corner
    meta_entry -> windowBase[0] = -150.0; //x coordinate (m)
    meta_entry -> windowBase[1] = -150.0; //y coordinate (m)
    meta_entry -> windowBase[2] = 129.0;  //z coordinate (m)

    //x direction length
    meta_entry -> windowDir1[0] = 300.0; //300 m
    meta_entry -> windowDir1[1] = 0.0;
    meta_entry -> windowDir1[2] = 0.0;

    //y direction length
    meta_entry -> windowDir2[0] = 0.0;
    meta_entry -> windowDir2[1] = 300.0;  //300 m
    meta_entry -> windowDir2[2] = 0.0;

    meta -> Fill();
	
    outfile -> cd();
    flux -> Write();
    meta -> Write();
    outfile -> Close();
    file -> Close();
    delete entry;
    delete meta_entry;

    std::cout << "Successfully converted into gsimple_" << type << ".root" << std::endl;
    return 0;
}
