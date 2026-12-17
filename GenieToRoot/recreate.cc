//===========================================================================
//This code converts .ghep.root file into normal ROOT format 
//Usage: Make an executable file 'recreate' by typing 'make' in the terminal
//and convert your ROOT file using ./recreate input.ghep.root output.root
//===========================================================================

#include <iostream>
#include "/home/sejunkang/root/include/TFile.h"
#include "/home/sejunkang/root/include/TTree.h"
#include "/home/sejunkang/root/include/TSystem.h"

//GENIE Headers
#include "/home/sejunkang/genie/src/Framework/EventGen/EventRecord.h"
#include "/home/sejunkang/genie/src/Framework/GHEP/GHepParticle.h"
#include "/home/sejunkang/genie/src/Framework/GHEP/GHepRecord.h"
#include "/home/sejunkang/genie/src/Framework/Interaction/Interaction.h"
#include "/home/sejunkang/genie/src/Framework/Ntuple/NtpMCEventRecord.h"

int main(int argc, char** argv) {
    //Error message if not enough inputs are provided
    if (argc < 3) {
        std::cout << "Usage: ./recreate <input.ghep.root> <output.root>" << std::endl;
        return 1;
    }

    //Load GENIE dictionaries
    gSystem -> Load("libEG");
    gSystem -> Load("libGFwUtl");
    gSystem -> Load("libGFwMsg");
    gSystem -> Load("libGFwGHEP");
    gSystem -> Load("libGFwInt");
    gSystem -> Load("libGFwNtp");

    genie::NtpMCEventRecord::Class();

    char* input = argv[1];
    char* output = argv[2];

    //Input ghep.root file
    TFile *infile = TFile::Open(input, "READ");
    if (!infile || infile -> IsZombie()) {
        std::cerr << "Error opening input file : " << input << std::endl;
        return 1;
    }

    TTree *gtree = (TTree*) infile -> Get("gtree");
    if (!gtree) {
        std::cerr << "Error: 'gtree' not found in input file!" << std::endl;
        infile -> Close();
        return 1;
    }

    genie::NtpMCEventRecord *mcrec = nullptr;
    gtree -> SetBranchAddress("gmcrec", &mcrec);

    //Output root file
    TFile *outfile = TFile::Open(output, "RECREATE");
    TTree *outtree = new TTree("tree", "Neutrino Interaction Results");

    //----------------------------------------------------------------------------------
    //Extract informations from infile
    //----------------------------------------------------------------------------------

    //----------------------------------------------------------------------------------
    //1. Event Level & Interaction Metadata of neutrinos
    //----------------------------------------------------------------------------------
    int eid;
    double prob;
    double weight;
    double xsec;
    
    //Boolean flags for bosonic processes
    int isCC, isNC, isEM, isWeak;   //Charged current, Neutral current, Electromagnetic, Weak

    //Boolean flags for physical processes in matter
    int isQel, isRes, isDis, isCoh, isMec;  //Quasi-elastic scattering, Resonant production, 
                                            //Deep inelastic scattering, Coherent scattering, Meson exchange current

    //Informations of nucleons that neutrinos hit
    int Z, A, pdg_nuc, pdg_q;    //Z, A, PDG code of nucleon, PDG code of quark
    
    //Event interaction vertex (m, ns)
    double vtxx, vtxy, vtxz, vtxt;

    //Kinematics of neutrinos
    double E_nu, Q2, W, x, y, q0, q3;   //Neutrino energy, Q^2 parameter (4-Momentum transfer squared, = q3^2 - q0^2), 
                                        //Hadronic invariant mass, Bjorken x parameter, Inelasticity,
                                        //Transferred 4-Momentum time component, Transferred 4-Momentum space component magnitude (|q|)

    //----------------------------------------------------------------------------------
    // 2. Information of the generated particles
    //----------------------------------------------------------------------------------
    int n_part; //Number of particles/entries in GHEP event record
    const int MaxIdx = 2000;    //Maximum index that the arrays can have (To protect memory)

    int pdg[MaxIdx];
    int status[MaxIdx]; //0: Init, 1: Final, 2: Decay, 3: Medium, 11: Target Nucleon, 14: Hadron in Nucleus
    int first_mother[MaxIdx];   //First index of mother particles in the array (-1 when primary)
    int last_mother[MaxIdx];    //Last index of mother particles in the array
    int first_daughter[MaxIdx]; //First index of daughter particles in the array
    int last_daughter[MaxIdx];  //Last index of daughter particles in the array

    //4-Momentum & Mass (GeV)
    double px[MaxIdx], py[MaxIdx], pz[MaxIdx], E[MaxIdx], m[MaxIdx];
    
    //4-Position Vertex inside nucleus (fm, ys, local position)
    double vtxx_local[MaxIdx], vtxy_local[MaxIdx], vtxz_local[MaxIdx], vtxt_local[MaxIdx];

    //----------------------------------------------------------------------------------
    //Link the informations in outtree
    //----------------------------------------------------------------------------------
    outtree -> Branch("eid", &eid, "eid/I");
    outtree -> Branch("prob", &prob, "prob/D");
    outtree -> Branch("weight", &weight, "weight/D");
    outtree -> Branch("xsec", &xsec, "xsec/D");

    outtree -> Branch("isCC", &isCC, "isCC/I");
    outtree -> Branch("isNC", &isNC, "isNC/I");
    outtree -> Branch("isEM", &isEM, "isEM/I");
    outtree -> Branch("isWeak", &isWeak, "isWeak/I");

    outtree -> Branch("isQel", &isQel, "isQel/I");
    outtree -> Branch("isRes", &isRes, "isRes/I");
    outtree -> Branch("isDis", &isDis, "isDis/I");
    outtree -> Branch("isCoh", &isCoh, "isCoh/I");
    outtree -> Branch("isMec", &isMec, "isMec/I");

    outtree -> Branch("Z", &Z, "Z/I");
    outtree -> Branch("A", &A, "A/I");
    outtree -> Branch("pdg_nuc", &pdg_nuc, "pdg_nuc/I");
    outtree -> Branch("pdg_q", &pdg_q, "pdg_q/I");

    outtree -> Branch("vtxx", &vtxx, "vtxx/D");
    outtree -> Branch("vtxy", &vtxy, "vtxy/D");
    outtree -> Branch("vtxz", &vtxz, "vtxz/D");
    outtree -> Branch("vtxt", &vtxt, "vtxt/D");

    outtree -> Branch("E_nu", &E_nu, "E_nu/D");
    outtree -> Branch("Q2", &Q2, "Q2/D");
    outtree -> Branch("W", &W, "W/D");
    outtree -> Branch("x", &x, "x/D");
    outtree -> Branch("y", &y, "y/D");
    outtree -> Branch("q0", &q0, "q0/D");
    outtree -> Branch("q3", &q3, "q3/D");

    outtree -> Branch("n_part", &n_part, "n_part/I");
    outtree -> Branch("pdg", pdg, "pdg[n_part]/I");
    outtree -> Branch("status", status, "status[n_part]/I");
    outtree -> Branch("first_mother", first_mother, "first_mother[n_part]/I");
    outtree -> Branch("last_mother", last_mother, "last_mother[n_part]/I");
    outtree -> Branch("first_daughter", first_daughter, "first_daughter[n_part]/I");
    outtree -> Branch("last_daughter", last_daughter, "last_daughter[n_part]/I");

    outtree -> Branch("px", px, "px[n_part]/D");
    outtree -> Branch("py", py, "py[n_part]/D");
    outtree -> Branch("pz", pz, "pz[n_part]/D");
    outtree -> Branch("E", E, "E[n_part]/D");
    outtree -> Branch("m", m, "m[n_part]/D");

    outtree -> Branch("vtxx_local", vtxx_local, "vtxx_local[n_part]/D");
    outtree -> Branch("vtxy_local", vtxy_local, "vtxy_local[n_part]/D");
    outtree -> Branch("vtxz_local", vtxz_local, "vtxz_local[n_part]/D");
    outtree -> Branch("vtxt_local", vtxt_local, "vtxt_local[n_part]/D");

    //Save data in each branches
    Long64_t entNum = gtree -> GetEntries();

    for (Long64_t i = 0; i < entNum; i++) {
        infile -> cd();
        gtree -> GetEntry(i);

        if (!mcrec || !(mcrec -> event)) {
            std::cerr << "Warning: Null event record at entry " << i << std::endl;
            continue;
        }

        genie::EventRecord *evRec = mcrec -> event;
        genie::Interaction *summary = evRec -> Summary();

        if (!summary) {
            std::cerr << "Warning: Null interaction summary at entry " << i << std::endl;
            continue;
        }

        eid = (int) i;
	prob = evRec -> Probability();
        weight = evRec -> Weight();
        xsec = evRec -> XSec();

        isCC = summary -> ProcInfo().IsWeakCC() ? 1 : 0;
        isNC = summary -> ProcInfo().IsWeakNC() ? 1 : 0;
        isEM = summary -> ProcInfo().IsEM() ? 1 : 0;
        isWeak = summary -> ProcInfo().IsWeak() ? 1 : 0;

        isQel = summary -> ProcInfo().IsQuasiElastic() ? 1 : 0;
        isRes = summary -> ProcInfo().IsResonant() ? 1 : 0;
        isDis = summary -> ProcInfo().IsDeepInelastic() ? 1 : 0;
        isCoh = summary -> ProcInfo().IsCoherentProduction() ? 1 : 0;
        isMec = summary -> ProcInfo().IsMEC() ? 1 : 0;

        const genie::Target &tgt = summary -> InitState().Tgt();
        Z = tgt.Z();
        A = tgt.A();
        pdg_nuc = tgt.HitNucPdg();
        pdg_q = tgt.HitQrkPdg();

        if (evRec -> Vertex()) {
            vtxx = evRec -> Vertex() -> X(); //m
            vtxy = evRec -> Vertex() -> Y(); //m
            vtxz = evRec -> Vertex() -> Z(); //m
            vtxt = evRec -> Vertex() -> T(); //ns
        }
        else vtxx = vtxy = vtxz = vtxt = -9999.0;

        const TLorentzVector &p4_nu = *(summary -> InitState().GetProbeP4());
        const TLorentzVector &p4_lepton = summary -> Kine().FSLeptonP4();
        TLorentzVector q = p4_nu - p4_lepton;

        E_nu = p4_nu.E();
        Q2 = summary -> Kine().Q2(true);
        W = summary -> Kine().W(true);
        x = summary -> Kine().x(true);
        y = summary -> Kine().y(true);

        q0 = q.E();
        q3 = q.P();

        int idx = 0;
        for (int j = 0; j < evRec -> GetEntries(); j++) {
            genie::GHepParticle *particle = evRec -> Particle(j);
            
            pdg[idx] = particle -> Pdg();
            status[idx] = (int) particle -> Status();
            first_mother[idx] = particle -> FirstMother();
            last_mother[idx] = particle -> LastMother();
            first_daughter[idx] = particle -> FirstDaughter();
            last_daughter[idx] = particle -> LastDaughter();

            px[idx] = particle -> Px();
            py[idx] = particle -> Py();
            pz[idx] = particle -> Pz();
            E[idx] = particle -> E();
            m[idx] = particle -> Mass();

            vtxx_local[idx] = particle -> Vx();
            vtxy_local[idx] = particle -> Vy();
            vtxz_local[idx] = particle -> Vz();
            vtxt_local[idx] = particle -> Vt();

            idx++;
            if (idx >= MaxIdx) break;
        }
        n_part = idx;

        outfile -> cd();
        outtree -> Fill();
        mcrec -> Clear();
    }

    outfile -> Write();
    outfile -> Close();
    infile -> Close();

    std::cout << "Successfully converted into " << output << std::endl;
    return 0;
}
