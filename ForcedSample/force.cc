// GENIE R-3_06_02. Use one mixed nuclear CC+NC draw per incident GSimple ray.
// Offline check mode only evaluates tables and traces rays.
#include "Framework/Algorithm/AlgConfigPool.h"
#include "Framework/Conventions/Constants.h"
#include "Framework/Conventions/Units.h"
#include "Framework/EventGen/EventRecord.h"
#include "Framework/EventGen/GEVGDriver.h"
#include "Framework/EventGen/GFluxI.h"
#include "Framework/EventGen/GMCJDriver.h"
#include "Framework/EventGen/InteractionList.h"
#include "Framework/EventGen/PathLengthList.h"
#include "Framework/Interaction/Interaction.h"
#include "Framework/Ntuple/NtpWriter.h"
#include "Framework/Numerical/Spline.h"
#include "Framework/ParticleData/PDGCodeList.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Framework/Utils/AppInit.h"
#include "Framework/Utils/RunOpt.h"
#include "Tools/Flux/GSimpleNtpFlux.h"
#include "Tools/Geometry/ROOTGeomAnalyzer.h"

#include <TFile.h>
#include <TGeoManager.h>
#include <TGeoVolume.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace {
using namespace genie;
constexpr char listName[] = "SandCCNC";
constexpr int sumKnots = 100;    // GMCJDriver default
constexpr double eMin = 0.01;    // GeV, G18_10a_02_11a XML lower limit
void require(bool ok, const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}

// Keep GENIE's own GDML navigation and vertex sampler. Restrict its target
// list to the elements in SandLog, since the world also contains air.
class Sand : public geometry::ROOTGeomAnalyzer {
    PDGCodeList nuclei;
    PathLengthList column;
public:
    explicit Sand(const char* file) : ROOTGeomAnalyzer(file) {
        SetLengthUnits(units::cm);
        SetDensityUnits(units::g_cm3);
        SetWeightWithDensity(true);
        SetTopVolName("SandLog");
        auto* volume = GetGeometry()->GetTopVolume();
        require(volume && std::string(volume->GetName())=="SandLog", "Missing SandLog");
        auto* mat = dynamic_cast<TGeoMixture*>(volume->GetMaterial());
        require(mat && mat->GetNelements()==2 && volume->GetNdaughters()==0,
                "Expected the homogeneous Si/O SandLog in SandVolume.gdml");
        for (int i=0; i<mat->GetNelements(); ++i)
            nuclei.push_back(GetTargetPdgCode(mat, i));
        require(nuclei.ExistsInPDGCodeList(1000080160) && nuclei.ExistsInPDGCodeList(1000140280),
                "Expected ROOT geometry targets O-16 and Si-28");
    }
    const PDGCodeList& ListOfTargetNuclei() override { return nuclei; }
    const PathLengthList& ComputePathLengths(const TLorentzVector& x,
                                            const TLorentzVector& p) override {
        const auto& all = ROOTGeomAnalyzer::ComputePathLengths(x,p);
        for (int ion : nuclei) column[ion] = all.at(ion);
        return column;
    }
};

// Mirror GENIE's two decisions. GMCJDriver uses the interpolated total to
// choose the element. PhysInteractionSelector uses partial cross sections
// at this exact energy to choose the process on that element.
struct Rates {
    GEVGDriver driver;
    struct Mode { const Spline* xs; bool cc; double end; };
    std::vector<Mode> modes;
    void setup(int nu, int ion, double eMax) {
        driver.SetEventGeneratorList(listName);
        driver.Configure(InitialState(ion,nu));
        driver.UseSplines();
        const auto* list=driver.Interactions();
        require(list && !list->empty(),"Empty GENIE interaction list");
        bool hasCC=false, hasNC=false;
        for (auto* ia : *list) {
            const auto& p = ia->ProcInfo();
            require(p.IsWeakCC()!=p.IsWeakNC() && !p.IsElectronScattering(),
                    "Expected nuclear CC and NC only");
            const Spline* s = driver.XSecSpline(ia);
            require(s && s->NKnots()>=2, "Missing spline for "+ia->AsString());
            modes.push_back({s,p.IsWeakCC(),0.});
            hasCC |= p.IsWeakCC();
            hasNC |= p.IsWeakNC();
        }
        require(hasCC && hasNC,"Empty GENIE channel");
        const auto range = driver.ValidEnergyRange();
        require(eMax>range.min && eMax<range.max,"Invalid flux energy cap");
        driver.CreateXSecSumSpline(sumKnots, range.min, eMax, true);
    }
    double ccFraction(double energy) {
        // Reproduce the ordered, first-matching bin test in GENIE 3.06.02.
        // Each bin contributes only the part of [0,total) not already covered.
        // This also handles small downward interpolations near thresholds.
        double total=0.;
        for (auto& m : modes) {
            require(energy<m.xs->XMax(),"Energy exceeds spline coverage");
            if (energy>=m.xs->XMin() && !m.xs->ClosestKnotValueIsZero(energy,"-"))
                total += m.xs->Evaluate(energy);
            m.end = total;
        }
        require(total>0. && std::isfinite(total),"No selectable GENIE process at this energy");
        double covered=0., cc=0., nc=0.;
        for (const auto& m : modes) {
            const double edge = std::min(total,m.end);
            if (edge<=covered) continue;
            if (m.cc) cc += edge-covered;
            else      nc += edge-covered;
            covered=edge;
        }
        return cc/(cc+nc);
    }
};
using Tables = std::map<std::pair<int,int>, Rates>;
struct Result { double tau=0., ccFrac=0.; };

Result evaluate(Tables& rates, const PathLengthList& column, int nu, double energy) {
    Result out;
    double cc=0., nc=0.;
    for (const auto& [ion, kgPerM2] : column) {
        require(std::isfinite(kgPerM2) && kgPerM2>=0.,"Bad material column");
        if (!kgPerM2) continue;
        auto& r = rates.at({nu,ion});
        const double sigma = r.driver.XSecSumSpline()->Evaluate(energy)/units::cm2;
        const double depth = constants::kNA * (sigma * (kgPerM2 * 0.1)) / pdg::IonPdgCodeToA(ion);
        require(std::isfinite(depth) && depth>=0., "Invalid GENIE optical depth");
        if (!depth) continue;
        const double f = r.ccFraction(energy);
        cc += depth*f;
        nc += depth*(1.-f);
        out.tau += depth;
    }
    if (out.tau>0.) out.ccFrac = cc/(cc+nc);
    return out;
}

// One GSimple entry at a time. A call to GenerateNext cannot wrap the flux.
class Beam : public GFluxI {
    PDGCodeList codes;
    double maxEnergy;
    TLorentzVector p4, x4;
    int pdgCode = 0;
    long index = -1;
    bool ready = false;
public:
    explicit Beam(double limit) : maxEnergy(limit) {
        for (int id : {12,-12,14,-14,16,-16}) codes.push_back(id);
    }
    void load(long i, const flux::GSimpleNtpEntry& nu) {
        index = i;
        pdgCode = nu.pdg;
        p4.SetPxPyPzE(nu.px,nu.py,nu.pz,nu.E);
        x4.SetXYZT(nu.vtxx,nu.vtxy,nu.vtxz,nu.vtxt);
        require(codes.ExistsInPDGCodeList(pdgCode) && nu.wgt==1.,
                "Expected an unweighted active neutrino");
        require(std::isfinite(x4.P()) && std::isfinite(x4.T()) &&
                nu.E>0. && nu.E<maxEnergy && std::abs(p4.P()-nu.E)<1.e-4*nu.E,
                "Check GSimple energy, maximum energy and four-vectors");
        ready = true;
    }
    const PDGCodeList& FluxParticles() override { return codes; }
    double MaxEnergy() override { return maxEnergy; }
    bool GenerateNext() override { bool ok=ready; ready=false; return ok; }
    bool End() override { return !ready; }
    int PdgCode() override { return pdgCode; }
    double Weight() override { return 1.; }
    long Index() override { return index; }
    const TLorentzVector& Momentum() override { return p4; }
    const TLorentzVector& Position() override { return x4; }
    void Clear(Option_t*) override { ready=false; }
    void GenerateWeighted(bool) override {}
};
} // namespace

int main(int argc, char** argv)
{
    Long64_t i = -1;
    try {
        require(argc==8, "Usage: force gsimple.root SandVolume.gdml splines.xml "
                         "out.ghep.root|--check rank nranks seed");
        const bool check = std::string(argv[4])=="--check";
        const int rank=std::stoi(argv[5]), ranks=std::stoi(argv[6]);
        const long seed=std::stol(argv[7]);
        require(rank>=0 && rank<ranks && seed>0, "Invalid rank, number of jobs or seed");
        require(check || access(argv[4],F_OK)!=0, "Output already exists");
        for (int j=1; j<=3; ++j) require(bool(std::ifstream(argv[j])), "Cannot open "+std::string(argv[j]));

        auto* options=genie::RunOpt::Instance();
        options->SetTuneName("G18_10a_02_11a");
        options->SetEventGeneratorList(listName);
        options->BuildTune();
        genie::utils::app_init::RandGen(seed);
        genie::utils::app_init::XSecTable(argv[3],true);
        auto* pool=genie::AlgConfigPool::Instance();
        require(pool->FindRegistry("genie::EventGeneratorListAssembler",listName),
                "Missing local SandCCNC configuration. Use GenerateForced.sh");
        auto* selector=pool->FindRegistry("genie::PhysInteractionSelector","Default");
        require(selector && selector->GetBool("UseStoredXSecs"),"Enable GENIE's spline-based selector");

        TFile input(argv[1],"READ");
        auto* rays=input.Get<TTree>("flux");
        auto* meta=input.Get<TTree>("meta");
        require(rays && rays->GetEntries()>0, "Missing or empty flux tree");
        double eMax=meta && meta->GetLeaf("maxEnergy") ? meta->GetMaximum("maxEnergy") : 0.;
        if (!(eMax>0.)) eMax=rays->GetMaximum("E");
        require(eMax>0. && std::isfinite(eMax), "Missing maximum flux energy");
        // A small margin keeps the highest-energy ray inside the sum spline.
        Beam beam(std::max(0.1,eMax*1.00001));
        genie::flux::GSimpleNtpEntry row;
        auto* entry=&row;
        require(rays->SetBranchAddress("entry",&entry)>=0,"Expected GSimple flux.entry");
        Sand sand(argv[2]);
        Tables rates;
        for (int nu : beam.FluxParticles())
            for (int ion : sand.ListOfTargetNuclei())
                rates[{nu,ion}].setup(nu,ion,beam.MaxEnergy());

        genie::GMCJDriver job;
        job.SetEventGeneratorList(listName);
        job.UseFluxDriver(&beam);
        job.UseGeomAnalyzer(&sand);
        job.SetXSecSplineNbins(sumKnots);
        job.KeepOnThrowingFluxNeutrinos(false);
        job.ForceInteraction();
        job.Configure(); // per-process splines loaded from XML, no gmkspl

        TTree::SetMaxTreeSize(1LL<<60);
        double ccFrac=0.;
        std::unique_ptr<genie::NtpWriter> out;
        if (!check) {
            out=std::make_unique<genie::NtpWriter>(genie::kNFGHEP,rank+1,seed);
            out->CustomizeFilename(argv[4]);
            out->Initialize();
            TTree* gtree=out->EventTree();
            require(gtree && gtree->Branch("fluxEntry",&i,"fluxEntry/L") &&
                    gtree->Branch("sandCCFrac",&ccFrac,"sandCCFrac/D"),"Cannot attach GHEP branches");
        }

        const Long64_t n=rays->GetEntries();
        const auto boundary=[&](int k) { return n/ranks*k + std::min<Long64_t>(k,n%ranks); };
        const Long64_t first=boundary(rank), end=boundary(rank+1);
        Long64_t accepted=0, misses=0, below=0, zero=0;
        for (i=first; i<end; ++i) {
            require(rays->GetEntry(i)>0 && entry,"Cannot read GSimple entry");
            beam.load(i,*entry);
            const auto& column=sand.ComputePathLengths(beam.Position(),beam.Momentum());
            if (column.AreAllZero()) { ++misses; continue; }
            if (entry->E<eMin) { ++below; continue; }
            const auto result=evaluate(rates,column,entry->pdg,entry->E);
            if (result.tau==0.) { ++zero; continue; }
            ccFrac=result.ccFrac;
            if (check) {
                if (accepted<8) std::cout<<std::setprecision(12)<<"fluxEntry="<<i<<" PDG="<<entry->pdg
                    <<" prob="<<-std::expm1(-result.tau)<<" ccFrac="<<ccFrac<<'\n';
            } else {
                std::unique_ptr<genie::EventRecord> ev(job.GenerateEvent());
                require(ev && ev->Summary() && !ev->IsUnphysical(),"No valid forced interaction");
                const auto& p=ev->Summary()->ProcInfo();
                require(p.IsWeakCC()!=p.IsWeakNC() && !p.IsElectronScattering(),"Unexpected process");
                const double tau=ev->Probability();
                require(std::abs(tau-result.tau)<=1.e-10*result.tau,"Path or spline mismatch");
                // The native factor uses 1-exp(-tau) in GENIE 3.06.02.
                // An additional kinematics weight would change the meaning of prob.
                require(ev->Weight()==1.-std::exp(-tau),"Non-unit GENIE kinematic weight");
                require(accepted<=std::numeric_limits<int>::max(),"Use more ranks for this flux");
                out->AddEventRecord(static_cast<int>(accepted),ev.get());
                require(out->EventTree()->GetEntries()==accepted+1 &&
                        !out->EventTree()->GetCurrentFile()->TestBit(TFile::kWriteError),"GHEP write error");
            }
            ++accepted;
        }
        if (out) out->Save();
        rays->ResetBranchAddresses();
        std::cout<<"Entries ["<<first<<", "<<end<<")  missed="<<misses
                 <<" below 10 MeV="<<below<<" zero rate="<<zero
                 <<(check?" eligible=":" generated=")<<accepted<<std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"force: "<<e.what();
        if (i>=0) std::cerr<<" at flux entry "<<i;
        std::cerr<<std::endl;
        return 1;
    }
}
