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

#include <TDirectory.h>
#include <TFile.h>
#include <TGeoManager.h>
#include <TGeoVolume.h>
#include <TTree.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace {
using namespace genie;
constexpr char listName[] = "SandCCNC";
constexpr int sumKnots = 100;    // GMCJDriver default
constexpr double eMin = 0.01;    // Original analysis cut in GeV, not a reaction threshold
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
constexpr auto progressPeriod = std::chrono::seconds(10);

std::string durationText(double seconds) {
    if (!std::isfinite(seconds) || seconds<0. || seconds>=9.e18) return "--:--:--";
    const auto s=static_cast<long long>(seconds);
    std::ostringstream text;
    text<<std::setfill('0')<<std::setw(2)<<s/3600<<':'
        <<std::setw(2)<<(s/60)%60<<':'<<std::setw(2)<<s%60;
    return text.str();
}

// Isolate diagnostics from changes to the stream format made by GENIE.
std::string probabilityText(long double value) {
    std::ostringstream text;
    text<<std::scientific<<std::setprecision(12)<<value;
    return text.str();
}

void require(bool ok, const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}

int parsePdg(const std::string& value) {
    for (int code : {12,-12,14,-14,16,-16})
        if (value==std::to_string(code)) return code;
    throw std::runtime_error("Expected a signed neutrino PDG code (12, -12, 14, -14, 16 or -16)");
}

// No tune, geometry, cross-section or interaction generation is needed here.
// Stop reading as soon as the requested number of input rays has been found.
void selectInput(int argc, char** argv, Long64_t& i) {
    require(argc==6 || (argc==7 && std::string(argv[6])=="--g4-window"),
            "Usage: force --select flux.root PDG COUNT indices.txt [--g4-window]");
    const int code=parsePdg(argv[3]);
    const std::string countText=argv[4];
    std::size_t used=0;
    const Long64_t count=std::stoll(countText,&used);
    require(used==countText.size() && count>0,"Invalid input count");
    const bool g4Window=argc==7;
    require(!g4Window || code==14,"NuBiasRootIO.hh accepts only PDG 14");
    require(access(argv[5],F_OK)!=0,"Index file already exists");
    genie::flux::GSimpleNtpEntry row;
    auto* entry=&row;
    TFile input(argv[2],"READ");
    auto* rays=input.Get<TTree>("flux");
    require(rays && rays->GetEntries()>0,"Missing or empty flux tree");
    require(rays->SetBranchAddress("entry",&entry)>=0,"Expected GSimple flux.entry");
    const Long64_t n=rays->GetEntries();
    std::vector<Long64_t> selected;
    Long64_t inPrefix=0;
    for (i=0; i<n && static_cast<Long64_t>(selected.size())<count; ++i) {
        require(rays->GetEntry(i)>0 && entry,"Cannot read GSimple entry");
        if (entry->pdg!=code) continue;
        require(std::isfinite(entry->E) && entry->E>0.,"Invalid neutrino energy");
        if (g4Window && (entry->E<0.200 || entry->E>129.966)) continue; // GeV
        if (i<count) ++inPrefix;
        selected.push_back(i);
    }
    rays->ResetBranchAddresses();
    i=-1;
    require(static_cast<Long64_t>(selected.size())==count,
            "Only "+std::to_string(selected.size())+" input rays match, requested "+countText);
    std::ofstream list(argv[5]);
    require(bool(list),"Cannot create index file");
    for (Long64_t index : selected) list<<index<<'\n';
    list.close();
    require(bool(list),"Cannot save index file");
    std::cout<<"[selection] pdg="<<code<<" selected="<<count
             <<" g4Window="<<g4Window<<" matchingInFirst"<<count<<"="<<inPrefix
             <<" firstFluxEntry="<<selected.front()<<" lastFluxEntry="<<selected.back()
             <<" sourceEntriesExamined="<<selected.back()+1<<std::endl;
}

std::vector<Long64_t> readIndices(const char* file, Long64_t sourceSize) {
    std::ifstream in(file);
    require(bool(in),"Cannot open index file");
    std::vector<Long64_t> indices;
    std::string line;
    while (std::getline(in,line)) {
        std::size_t used=0;
        const Long64_t index=std::stoll(line,&used);
        require(used==line.size() && index>=0 && index<sourceSize &&
                (indices.empty() || index>indices.back()),
                "Expected strictly increasing, valid source indices");
        indices.push_back(index);
    }
    require(in.eof() && !in.bad() && !indices.empty(),"Empty or unreadable index file");
    return indices;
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
    struct Mode { const Spline* xs; bool cc; double end; std::string name; };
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
            modes.push_back({s,p.IsWeakCC(),0.,ia->AsString()});
            hasCC |= p.IsWeakCC();
            hasNC |= p.IsWeakNC();
        }
        require(hasCC && hasNC,"Empty GENIE channel");
        const auto range = driver.ValidEnergyRange();
        require(eMax>range.min && eMax<range.max,"Invalid flux energy cap");
        driver.CreateXSecSumSpline(sumKnots, range.min, eMax, true);
        require(driver.XSecSumSpline()!=nullptr,"Missing total cross-section spline");
    }
    double ccFraction(double energy, bool trace) {
        // Reproduce the ordered, first-matching bin test in GENIE 3.06.02.
        // Each bin contributes only the part of [0,total) not already covered.
        // This also handles small downward interpolations near thresholds.
        double total=0., partialSum=0.;
        for (auto& m : modes) {
            require(energy<m.xs->XMax(),"Energy exceeds spline coverage");
            if (energy>=m.xs->XMin()) {
                const bool veto = m.xs->ClosestKnotValueIsZero(energy,"-");
                if (!veto || trace) {
                    const double xs = m.xs->Evaluate(energy);
                    require(std::isfinite(xs),"Non-finite channel cross section");
                    if (!veto) total += xs;
                    if (trace) {
                        partialSum += std::max(0.,xs);
                        if (xs!=0.) std::cout<<"    "<<m.name<<" xs_cm2="<<xs/units::cm2
                                             <<" left_zero="<<veto<<'\n';
                    }
                }
            }
            m.end = total;
        }
        if (trace) std::cout<<"    sum_positive_partials_cm2="<<partialSum/units::cm2
                            <<" selector_sum_cm2="<<total/units::cm2<<'\n';
        require(total>=0. && std::isfinite(total),"Invalid sum of selector cross sections");
        if (total==0.) return missing;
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
struct Result { double tau=0., ccFrac=missing; bool belowRange=false; };

Result evaluate(Tables& rates, const PathLengthList& column, int nu, double energy, bool trace) {
    Result out;
    double cc=0., nc=0.;
    bool selectable=true;
    for (const auto& [ion, kgPerM2] : column) {
        require(std::isfinite(kgPerM2) && kgPerM2>=0.,"Bad material column");
        if (!kgPerM2) continue;
        auto& r = rates.at({nu,ion});
        const auto* sum=r.driver.XSecSumSpline();
        require(energy<sum->XMax(),"Energy exceeds total spline coverage");
        if (trace) std::cout<<"  target="<<ion<<" sum_min_GeV="<<sum->XMin()
                            <<" sum_max_GeV="<<sum->XMax()<<'\n';
        if (energy<sum->XMin()) { out.belowRange=true; continue; }
        const double sigma = sum->Evaluate(energy)/units::cm2;
        if (trace) std::cout<<"    sum_spline_cm2="<<sigma<<'\n';
        const double depth = constants::kNA * (sigma * (kgPerM2 * 0.1)) / pdg::IonPdgCodeToA(ion);
        require(std::isfinite(depth) && depth>=0., "Invalid GENIE optical depth");
        if (!depth && !trace) continue;
        const double f = r.ccFraction(energy,trace);
        if (!depth) continue;
        out.tau += depth;
        if (std::isnan(f)) { selectable=false; continue; }
        cc += depth*f;
        nc += depth*(1.-f);
    }
    require(std::isfinite(out.tau),"Non-finite total optical depth");
    if (out.belowRange) out.tau=missing;
    else if (out.tau>0. && selectable) out.ccFrac = cc/(cc+nc);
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
    explicit Beam(double limit, int onlyPdg=0) : maxEnergy(limit) {
        for (int id : {12,-12,14,-14,16,-16})
            if (!onlyPdg || id==onlyPdg) codes.push_back(id);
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
        if (argc>1 && std::string(argv[1])=="--select") {
            selectInput(argc,argv,i);
            return 0;
        }
        const bool filter=argc>=10 && std::string(argv[argc-2])=="-p";
        const int nargs=argc-(filter ? 2 : 0);
        const bool indexed=nargs>8 && std::string(argv[8])=="--indices";
        require(indexed ? (!filter && nargs==11) : (nargs>=8 && nargs<=10),
                "Usage: force gsimple.root SandVolume.gdml splines.xml "
                "out.ghep.root|--check rank nranks seed [firstEntry [count]] [-p PDG]");
        require(std::string(argv[argc-1])!="-p","Missing PDG code after -p");
        const int onlyPdg=filter ? parsePdg(argv[argc-1]) : (indexed ? parsePdg(argv[9]) : 0);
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
                "Missing local SandCCNC configuration. Check GXMLPATH.");
        auto* selector=pool->FindRegistry("genie::PhysInteractionSelector","Default");
        require(selector && selector->GetBool("UseStoredXSecs"),"Enable GENIE's spline-based selector");

        genie::flux::GSimpleNtpEntry row;
        auto* entry=&row;
        TFile input(argv[1],"READ");
        auto* rays=input.Get<TTree>("flux");
        auto* meta=input.Get<TTree>("meta");
        require(rays && rays->GetEntries()>0, "Missing or empty flux tree");
        double eMax=meta && meta->GetLeaf("maxEnergy") ? meta->GetMaximum("maxEnergy") : 0.;
        if (!(eMax>0.)) eMax=rays->GetMaximum("E");
        require(eMax>0. && std::isfinite(eMax), "Missing maximum flux energy");
        // A small margin keeps the highest-energy ray inside the sum spline.
        Beam beam(std::max(0.1,eMax*1.00001),onlyPdg);
        require(rays->SetBranchAddress("entry",&entry)>=0,"Expected GSimple flux.entry");
        const Long64_t sourceSize=rays->GetEntries();
        const bool explicitRange=!indexed && nargs>8;
        Long64_t first=0, end=sourceSize;
        if (explicitRange) {
            require(ranks==1,"An explicit entry range requires rank 0 of 1");
            first=std::stoll(argv[8]);
            const Long64_t count=nargs==10 ? std::stoll(argv[9]) : 1;
            require(first>=0 && first<sourceSize && count>0 && count<=sourceSize-first,
                    "Invalid entry range");
            end=first+count;
        }
        const Long64_t offset=first;
        std::vector<Long64_t> indices;
        if (indexed) indices=readIndices(argv[10],sourceSize);
        if (filter) {
            // Count matches in file order. Keep only this worker's requested
            // slice and stop scanning as soon as its last match is found.
            Long64_t matched=0;
            for (i=0; i<sourceSize && matched<end; ++i) {
                require(rays->GetEntry(i)>0 && entry,"Cannot read GSimple entry");
                if (entry->pdg!=onlyPdg) continue;
                if (matched>=first) indices.push_back(i);
                ++matched;
            }
            i=-1;
            require(matched>0 && (!explicitRange || matched==end),
                    "Only "+std::to_string(matched)+" input rays with PDG "+std::to_string(onlyPdg)
                    +(explicitRange ? ", needed "+std::to_string(end) : ""));
        }
        if (!explicitRange) {
            const Long64_t n=onlyPdg ? static_cast<Long64_t>(indices.size()) : sourceSize;
            const auto boundary=[&](int k) { return n/ranks*k + std::min<Long64_t>(k,n%ranks); };
            first=boundary(rank);
            end=boundary(rank+1);
        }
        const auto sourceIndex=[&](Long64_t pos) { return onlyPdg ? indices.at(pos-offset) : pos; };
        if (filter && first<end)
            std::cout<<"[selection] pdg="<<onlyPdg<<" matches=["<<first<<", "<<end
                     <<") firstFluxEntry="<<sourceIndex(first)<<" lastFluxEntry="<<sourceIndex(end-1)
                     <<std::endl;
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
        enum RayStatus { Generated, BelowCut, ZeroRate, NoChannel, NullEvent, BelowRange, NStatus };
        Long64_t counts[NStatus]={}, misses=0;
        Long64_t& accepted=counts[Generated];
        int pdg=0, status=0;
        double energy=0., modelP=missing, ccFrac=missing;
        long double nullP=0., totalP=0., expectedFirstDrawCC=0.;
        Long64_t pos=first;
        std::unique_ptr<genie::NtpWriter> out;
        std::unique_ptr<TTree> audit;
        if (!check) {
            out=std::make_unique<genie::NtpWriter>(genie::kNFGHEP,rank+1,seed);
            out->CustomizeFilename(argv[4]);
            out->Initialize();
            TTree* gtree=out->EventTree();
            require(gtree && gtree->Branch("fluxEntry",&i,"fluxEntry/L") &&
                    gtree->Branch("sandCCFrac",&ccFrac,"sandCCFrac/D"),"Cannot attach GHEP branches");
            require(gtree->GetCurrentFile(),"GHEP file is not open");
            TDirectory::TContext context(gtree->GetCurrentFile());
            audit=std::make_unique<TTree>("forceAudit",
                "Sand rays: 0=generated 1=belowCut 2=zeroRate 3=noChannel 4=nullEvent 5=belowSumRange");
            require(audit->Branch("fluxEntry",&i,"fluxEntry/L") &&
                    audit->Branch("pdg",&pdg,"pdg/I") &&
                    audit->Branch("EGeV",&energy,"EGeV/D") &&
                    audit->Branch("status",&status,"status/I") &&
                    audit->Branch("modelP",&modelP,"modelP/D") &&
                    audit->Branch("sandCCFrac",&ccFrac,"sandCCFrac/D"),"Cannot attach audit branches");
        }

        using Clock=std::chrono::steady_clock;
        const auto start=Clock::now();
        auto nextReport=start;
        const Long64_t assigned=end-first;
        const auto progress=[&](Long64_t done, bool finished) {
            const auto now=Clock::now();
            if (!finished && now<nextReport) return;
            nextReport=now+progressPeriod;
            const double elapsed=std::chrono::duration<double>(now-start).count();
            const double speed=elapsed>0. ? done/elapsed : 0.;
            const double eta=finished ? 0. : (speed>0. ? (assigned-done)/speed : missing);
            const double pct=finished ? 100. : std::min(99.99,100.*done/assigned);
            std::ostringstream line;
            line<<"[progress] rank="<<rank<<" ranks="<<ranks
                <<" input="<<done<<'/'<<assigned
                <<" ("<<std::fixed<<std::setprecision(2)<<pct<<"%)"
                <<(check ? " eligible=" : " generated=")<<accepted
                <<" nullEvent="<<counts[NullEvent]
                <<" skipped="<<done-accepted-counts[NullEvent]
                <<" rate="<<speed<<"/s elapsed="<<durationText(elapsed)
                <<" ETA="<<durationText(eta);
            if (finished) line<<(check ? " check-complete" : " saved");
            else line<<" nextEntry="<<sourceIndex(first+done);
            std::cerr<<line.str()<<std::endl;
        };

        const auto record=[&](RayStatus code) {
            status=static_cast<int>(code);
            if (audit) require(audit->Fill()>=0,"Cannot write audit row");
            if (std::isfinite(modelP)) totalP+=modelP;
            if (code==NullEvent) nullP+=modelP;
            if ((check && pos-first<8) || (code>=NoChannel && counts[code]<8)) {
                std::cout<<std::setprecision(12)<<"fluxEntry="<<i<<" pdg="<<pdg
                         <<" EGeV="<<energy<<" status="<<status
                         <<(check && code==Generated ? " (eligible only)" : "")<<" modelP="<<probabilityText(modelP)
                         <<" sandCCFrac="<<probabilityText(ccFrac)<<std::endl;
            }
            ++counts[code];
        };
        for (pos=first; pos<end; ++pos) {
            // pos is the selected ordinal; GHEP and the audit always store i.
            i=sourceIndex(pos);
            progress(pos-first,false);
            require(rays->GetEntry(i)>0 && entry,"Cannot read GSimple entry");
            require(!onlyPdg || entry->pdg==onlyPdg,"PDG mismatch in selected input");
            beam.load(i,*entry);
            pdg=entry->pdg;
            energy=entry->E;
            modelP=ccFrac=missing;
            const bool trace=check && pos-first<8;
            if (trace) std::cout<<std::defaultfloat<<std::setprecision(12)<<"Checking fluxEntry="<<i
                                <<" pdg="<<pdg<<" EGeV="<<energy<<'\n';
            const auto& column=sand.ComputePathLengths(beam.Position(),beam.Momentum());
            if (column.AreAllZero()) {
                if (trace) std::cout<<"  Missed SandLog\n";
                ++misses;
                continue;
            }
            if (energy<eMin) { record(BelowCut); continue; }
            const auto result=evaluate(rates,column,pdg,energy,trace);
            if (result.belowRange) { record(BelowRange); continue; }
            modelP=-std::expm1(-result.tau);
            if (result.tau==0.) { record(ZeroRate); continue; }
            ccFrac=result.ccFrac;
            if (std::isnan(ccFrac)) { record(NoChannel); continue; }
            require(ccFrac>=0. && ccFrac<=1.,"Invalid CC fraction");
            // Conditional CC draws in a forced sample, before regeneration or failures.
            // This is not a flux-weighted prediction of the physical interaction yield.
            expectedFirstDrawCC+=ccFrac;
            if (!check) {
                std::unique_ptr<genie::EventRecord> ev(job.GenerateEvent());
                if (!ev) { record(NullEvent); continue; }
                require(ev->Summary() && !ev->IsUnphysical(),"Invalid non-null event record");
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
            record(Generated); // In --check mode this only means eligible.
        }
        Long64_t audited=0;
        for (const auto count : counts) audited+=count;
        require(audited+misses==end-first,"Flux accounting mismatch");
        if (out) {
            {
                TDirectory::TContext context(out->EventTree()->GetCurrentFile());
                require(audit->GetEntries()==audited && audit->Write("",TObject::kOverwrite)>0,
                        "Cannot save forceAudit");
                audit.reset(); // remove from the file's list before NtpWriter closes it
            }
            out->Save();
        }
        rays->ResetBranchAddresses();
        progress(assigned,true);
        std::cout<<std::setprecision(12)<<"Entries ["<<first<<", "<<end<<")  missed="<<misses
                 <<" belowCut="<<counts[BelowCut]<<" zeroRate="<<counts[ZeroRate]
                 <<" noChannel="<<counts[NoChannel]<<" belowSumRange="<<counts[BelowRange]
                 <<(check?" eligible=":" generated=")<<accepted
                 <<" sumModelP_evaluated="<<probabilityText(totalP);
        if (onlyPdg) std::cout<<" range=selected pdg="<<onlyPdg
                              <<" expectedFirstDrawCC="<<probabilityText(expectedFirstDrawCC);
        if (!check) std::cout<<" nullEvent="<<counts[NullEvent]<<" sumModelP_null="<<probabilityText(nullP);
        std::cout<<std::endl;
        if (counts[NullEvent] || counts[NoChannel] || counts[BelowRange])
            std::cerr<<"WARNING: incomplete event sample. Review the diagnostic counts before analysis.\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"force: "<<e.what();
        if (i>=0) std::cerr<<" at flux entry "<<i;
        std::cerr<<std::endl;
        return 1;
    }
}
