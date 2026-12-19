// =============================================================================
// tgeant_to_root.cpp
//
// Converts one TGEANT ASCII output file (<runName>_runNNN.tgeant.gz, written
// with <saveASCII>true</saveASCII>) into a ROOT file and re-attaches the McMule
// event identity (mcmuleSeed, mcmuleEventNumber, sample) and the event weights
// (weight, generatorWeight) of the TGEANT input batch file ("Output" tree from
// Code/lhe_to_root.cpp -> Code/split_root.cpp) to every TGEANT event.
//
// Build (LCG_109 view):
//   g++ -O2 -std=c++17 tgeant_to_root.cpp $(root-config --cflags --libs) -lz -o tgeant_to_root
// Usage:
//   tgeant_to_root -t run.tgeant.gz -i input_batch.root -o out.root
//                  [--runinfo-from parent.root] [--settings settings.xml]
//                  [--tpc-waveforms] [--no-tracking] [--no-trigger] [--no-tpc-pads]
//                  [--no-hit-inout]
//                  [--rel-tol 2e-8] [--max-events N] [--compression 505]
// Exit code: 0 ok, 3 some TGEANT events unmatched, 4 TGEANT file incomplete/truncated,
//            1/2 errors (nothing useful written).
//
// -----------------------------------------------------------------------------
// WHY MATCHING IS NEEDED
// TGEANT (beam plugin "ROOTFile", T4ROOTFileBeam/T4ROOTFileProcess) reads the
// input tree sequentially, reads extra entries if the beam extrapolation fails,
// wraps around to entry 0 at the end, and only saves events in which the
// generator process actually fired. The ASCII file does not contain the input
// entry number or the weight. TGEANT does copy the outgoing McMule particles
// (scatteredPID/Energy/Momentum*) unchanged into #BEAMDATA (GeV, written with
// 9 significant digits). The beam four-vector in #BEAMDATA is the Geant4-tracked
// muon at the vertex (after energy loss in the material upstream), so it is NOT
// used for matching. Each TGEANT event is matched to the input entry whose
// outgoing particles have the same PDG ids (same order) and px,py,pz,E equal
// within a relative tolerance (default 2e-8, i.e. a few times the 9-digit
// rounding of the ASCII). Several candidates are resolved by the sequential
// read order of TGEANT (the next entry after the previously matched one wins)
// and the event is flagged as not unique.
//
// -----------------------------------------------------------------------------
// OUTPUT FILE LAYOUT
// Units: McMule/generator level in GeV (as in the input tree and #BEAMDATA);
//        TGEANT detector level in MeV, mm, ns (TGEANT conventions);
//        positions in the main reference system (MRS) of TGEANT.
//
// TTree "Events": one entry per TGEANT event
//  identity
//   tgRun            I   TGEANT run number (from "_runNNN" in the file name)
//   tgEvent          I   TGEANT event number (counts all simulated events, also
//                        unsaved ones, so it can have gaps)
//   tgProcTime       F   simulation time of this event [s]
//   trigMask         I   TGEANT trigger mask (PRM2022 trigger plugin)
//   fileIndex        I   entry of the "FileInfo" tree this event belongs to
//   inputFile        string  input batch ROOT file (TGEANT <path>)
//   inputEntry       L   matched entry of input "Output" tree (-1: unmatched)
//   nMatchCand       I   number of input entries compatible with this event
//   matchUnique      O   true if exactly one compatible input entry
//   matchMaxRelDiff  F   largest relative difference of the matched components
//   hasMcmuleId      O   true if the input has mcmuleSeed/mcmuleEventNumber
//   mcmuleSeed       I   McMule generator seed (-1 if absent/unmatched)
//   mcmuleEventNumber L  McMule LHE <event nev=...> (-1 if absent/unmatched)
//   sample           I   sample flag of lhe_to_root (-1 if absent/unmatched)
//   weight           D   event weight of the input (NaN if unmatched)
//   generatorWeight  D   original McMule weight (NaN if unmatched)
//   inputEntryInFile L   input branch entryInFile (old files: eventID), -1 if absent
//  TGEANT generator record (#BEAMDATA)
//   vtxX,vtxY,vtxZ   D   interaction vertex [mm]; vtxT D vertex time [ns]
//   generatorId      I   TGEANT generator code (10 = ROOTFile)
//   beamPID          I   PDG id of the beam particle
//   beamPx,beamPy,beamPz,beamE  D  beam muon at the vertex, after tracking [GeV]
//   nOut             I   number of outgoing generator particles (muon, proton, photons...)
//   outPID[nOut]     I   PDG id;  outPx,outPy,outPz,outE,outM [nOut] D [GeV]
//   outTrackId[nOut] I   Geant4 track id of the corresponding trajectory (-1 if not found)
//  McMule truth from the matched input entry (exact doubles; empty/NaN if unmatched)
//   mcVtxX,mcVtxY,mcVtxZ D [mm] (input vertex = beam start point before extrapolation)
//   mcBeamPID I; mcBeamE,mcBeamPx,mcBeamPy,mcBeamPz D [GeV]
//   nMc I; mcPID[nMc] I; mcE,mcPx,mcPy,mcPz [nMc] D [GeV]  (same order as out*)
//  Trajectories (TGEANT saves: incoming muon, all particles of the primary
//  vertex, all tracks that produced a saved hit, and their ancestors; pile-up last)
//   nTraj I; trajId,trajParent,trajPID [nTraj] I
//   trajX,trajY,trajZ [mm], trajT [ns], trajPx,trajPy,trajPz [MeV]  D  (start point only;
//   TGEANT does not write end points)
//   trajOrigin [nTraj] I   >=0: index into out* of the vertex particle this track
//                          descends from (or is); -1: beam family but not via the
//                          vertex (incoming muon, its delta electrons); -2: pile-up
//                          (other primary); -3: ancestry chain incomplete
//  Hit collections, one vector entry per hit. Prefix trk (#TRACKING), trig (#TRIGGER):
//   <p>N I; <p>Det string (TB name, e.g. FT01X1__); <p>DetId, <p>Ch, <p>TrackId, <p>PID I
//   <p>E F (total particle energy at first step) [MeV]; <p>T F [ns]; <p>Beta F
//   <p>Edep F [MeV]; <p>X,<p>Y,<p>Z F hit position = midpoint of entry and exit [mm]
//   <p>Xin,<p>Yin,<p>Zin / <p>Xout,<p>Yout,<p>Zout F  entry / exit point [mm]
//   (not written with --no-hit-inout; the midpoint <p>X,<p>Y,<p>Z is always written)
//   <p>Px,<p>Py,<p>Pz F momentum at first step [MeV]; <p>Origin I (as trajOrigin)
//   (one hit per primary-like track per channel; secondaries are merged into it)
//  Calorimeter (#CALORIMETER; one entry per cell, energy summed over all particles):
//   calN I; calDet string module type (SHASHLIK, GAMS, GAMSRH, MAINZ, OLGA, HCAL2...)
//   calCalo I  0=ECAL0 1=ECAL1 2=ECAL2 3=HCAL1 4=HCAL2 -1=unknown (from name and cell z)
//   calCell I  cell id (= TGEANT detector id = channel); calCellX,calCellY,calCellZ F
//              cell center [mm]; calEdep F summed deposited energy [MeV]
//   calTrackId, calPID I  contributing particle with the lowest track id
//   calT F [ns], calE F [MeV], calBeta F, calHitX/Y/Z F [mm], calPx/Py/Pz F [MeV]:
//              first step of that particle in the cell; calOrigin I (as trajOrigin)
//   caloSumE[5] F  summed calEdep per calorimeter, index as calCalo [MeV]
//  TPC ionization (#TPCIonization): tpi* with the same fields as trk* but
//   without Xin..Zout (TGEANT writes only one position)
//  TPC pads (#TPCPadHit; waveforms reduced to a summary per pad):
//   padN I; padDet string; padDetId, padCh I; padT0 F time of sample 0 [ns];
//   padDt F sampling time [ns]; padX,padY,padZ F pad position [mm]; padNSamples I
//   padBaseline F median of all samples [ADC]; padNoise F RMS around the baseline
//   outside the peak window, rounded to 0.1 ADC [ADC]; padPeak F max - baseline [ADC]; padPeakSample I;
//   (peak time = padT0 + padPeakSample*padDt [ns]); padMin F min - baseline [ADC];
//   padIntegral F sum(sample - baseline) in [peak-50, peak+60] samples [ADC*sample]
//   with --tpc-waveforms additionally padAmp (Short_t, raw ADC samples of all pads
//   concatenated in pad order; pad i starts at sum of padNSamples[0..i-1])
//  nRich, nPmt I  number of #RICH / #PMT entries (parsed but not stored; not used in PRM)
//
// TTree "FileInfo": one entry per converted TGEANT file (identity, run statistics,
//   match statistics, TGEANT seed and timing from #PROCESSING_TIME, completeness flag)
// TTree "InputEntries": one entry per input entry: how many TGEANT events used it
//   (nTgeantEvents) together with its McMule identity and weights -> acceptance/
//   normalization studies for the McMule events TGEANT never saved.
// TTree "RunInfo", "BatchInfo": copied unchanged from the input batch file if present
//   (RunInfo can also be taken from --runinfo-from <file>).
// TObjString "TGEANTSettings": the TGEANT settings XML used (if --settings was given).
// =============================================================================

#include <zlib.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "TFile.h"
#include "TLeaf.h"
#include "TObjString.h"
#include "TTree.h"

static const char *CONVERTER_VERSION = "tgeant_to_root.cpp 2026-12-19";
static const double NaN = std::numeric_limits<double>::quiet_NaN();

// -----------------------------------------------------------------------------
// Whitespace tokenizer on a gzip stream (the TGEANT reader is token based, too)
// -----------------------------------------------------------------------------
class GzTokenizer {
public:
    explicit GzTokenizer(const std::string &path) : buf_(1 << 22) {
        f_ = gzopen(path.c_str(), "rb");
        if (!f_) throw std::runtime_error("cannot open " + path);
        gzbuffer(f_, 1 << 20);
    }
    ~GzTokenizer() { if (f_) gzclose(f_); }

    // Next whitespace-separated token; false at end of file.
    bool next(std::string_view &tok) {
        for (;;) {
            while (pos_ < end_ && isspace_(buf_[pos_])) ++pos_;
            if (pos_ < end_) break;
            if (!fill()) return false;
        }
        size_t e = pos_;
        for (;;) {
            while (e < end_ && !isspace_(buf_[e])) ++e;
            if (e < end_ || eof_) break;
            const size_t off = e - pos_;
            if (!fill()) { e = pos_ + off; break; }
            e = pos_ + off;
        }
        tok = std::string_view(buf_.data() + pos_, e - pos_);
        pos_ = e;
        return true;
    }
    // Rest of the current line (used for the "*" header lines).
    std::string restOfLine() {
        std::string s;
        for (;;) {
            while (pos_ < end_ && buf_[pos_] != '\n') s += buf_[pos_++];
            if (pos_ < end_) { ++pos_; break; }
            if (!fill()) break;
        }
        return s;
    }
    bool gzError() const { return gzerr_; }

private:
    static bool isspace_(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }
    // Keeps [pos_, end_) and appends new data; false if nothing could be read.
    bool fill() {
        if (eof_) return false;
        const size_t keep = end_ - pos_;
        if (keep > 0 && pos_ > 0) std::memmove(buf_.data(), buf_.data() + pos_, keep);
        pos_ = 0;
        end_ = keep;
        if (end_ == buf_.size()) buf_.resize(buf_.size() * 2);
        const int n = gzread(f_, buf_.data() + end_, static_cast<unsigned>(buf_.size() - end_));
        if (n < 0) { gzerr_ = true; eof_ = true; return false; }
        if (n == 0) { eof_ = true; return false; }
        end_ += n;
        return true;
    }
    gzFile f_ = nullptr;
    std::vector<char> buf_;
    size_t pos_ = 0, end_ = 0;
    bool eof_ = false, gzerr_ = false;
};

struct FormatError : std::runtime_error { using std::runtime_error::runtime_error; };

template <class T> static T toNum(std::string_view s) {
    T v{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size()) {
        // iostream writes e.g. "-nan"/"inf"; from_chars accepts them, other junk is an error
        throw FormatError("cannot parse number '" + std::string(s) + "'");
    }
    return v;
}

class Reader {
public:
    explicit Reader(GzTokenizer &t) : t_(t) {}
    std::string_view tok() {
        std::string_view s;
        if (!t_.next(s)) throw FormatError("unexpected end of file");
        return s;
    }
    double d() { return toNum<double>(tok()); }
    int i() { return toNum<int>(tok()); }
    long long l() { return toNum<long long>(tok()); }
    std::string str() { return std::string(tok()); }
private:
    GzTokenizer &t_;
};

// -----------------------------------------------------------------------------
// Input "Output" tree, loaded into memory
// -----------------------------------------------------------------------------
struct InputEvent {
    std::vector<int> pid;
    std::vector<std::array<double, 4>> p;   // px,py,pz,E [GeV]
    double vx = 0, vy = 0, vz = 0;
    int beamPID = 0;
    double beamE = 0, bpx = 0, bpy = 0, bpz = 0;
    double weight = NaN, generatorWeight = NaN;
    int seed = -1, sample = -1;
    long long nev = -1, entryInFile = -1;
};

static TLeaf *optLeaf(TTree *t, const char *name) {
    return t->GetBranch(name) ? t->GetLeaf(name) : nullptr;
}

static std::vector<InputEvent> loadInput(TTree *t, bool &hasId) {
    std::vector<int> *pid = nullptr;
    std::vector<double> *e = nullptr, *px = nullptr, *py = nullptr, *pz = nullptr;
    for (const char *b : {"scatteredPID", "scatteredEnergy", "scatteredMomentumX", "scatteredMomentumY",
                          "scatteredMomentumZ", "vertexX", "vertexY", "vertexZ", "beamPID", "beamEnergy",
                          "beamMomentumX", "beamMomentumY", "beamMomentumZ"})
        if (!t->GetBranch(b)) throw std::runtime_error(std::string("input tree lacks branch ") + b);
    t->SetBranchAddress("scatteredPID", &pid);
    t->SetBranchAddress("scatteredEnergy", &e);
    t->SetBranchAddress("scatteredMomentumX", &px);
    t->SetBranchAddress("scatteredMomentumY", &py);
    t->SetBranchAddress("scatteredMomentumZ", &pz);
    // Scalars and optional branches are read through TLeaf (independent of the stored type).
    TLeaf *lvx = t->GetLeaf("vertexX"), *lvy = t->GetLeaf("vertexY"), *lvz = t->GetLeaf("vertexZ");
    TLeaf *lbpid = t->GetLeaf("beamPID"), *lbe = t->GetLeaf("beamEnergy");
    TLeaf *lbx = t->GetLeaf("beamMomentumX"), *lby = t->GetLeaf("beamMomentumY"), *lbz = t->GetLeaf("beamMomentumZ");
    TLeaf *lw = optLeaf(t, "weight"), *lgw = optLeaf(t, "generatorWeight");
    TLeaf *lseed = optLeaf(t, "mcmuleSeed"), *lnev = optLeaf(t, "mcmuleEventNumber"), *lsample = optLeaf(t, "sample");
    TLeaf *lentry = optLeaf(t, "entryInFile");
    if (!lentry) lentry = optLeaf(t, "eventID");   // older lhe_to_root versions
    hasId = lseed && lnev;

    const Long64_t n = t->GetEntries();
    std::vector<InputEvent> out(n);
    for (Long64_t k = 0; k < n; ++k) {
        if (t->GetEntry(k) <= 0) throw std::runtime_error("cannot read input entry " + std::to_string(k));
        InputEvent &ev = out[k];
        const size_t m = pid->size();
        if (e->size() != m || px->size() != m || py->size() != m || pz->size() != m)
            throw std::runtime_error("inconsistent scattered* vector sizes in input entry " + std::to_string(k));
        ev.pid = *pid;
        ev.p.resize(m);
        for (size_t j = 0; j < m; ++j) ev.p[j] = {(*px)[j], (*py)[j], (*pz)[j], (*e)[j]};
        ev.vx = lvx->GetValue(); ev.vy = lvy->GetValue(); ev.vz = lvz->GetValue();
        ev.beamPID = static_cast<int>(lbpid->GetValueLong64());
        ev.beamE = lbe->GetValue(); ev.bpx = lbx->GetValue(); ev.bpy = lby->GetValue(); ev.bpz = lbz->GetValue();
        if (lw) ev.weight = lw->GetValue();
        if (lgw) ev.generatorWeight = lgw->GetValue();
        if (lseed) ev.seed = static_cast<int>(lseed->GetValueLong64());
        if (lnev) ev.nev = lnev->GetValueLong64();
        if (lsample) ev.sample = static_cast<int>(lsample->GetValueLong64());
        if (lentry) ev.entryInFile = lentry->GetValueLong64();
    }
    t->ResetBranchAddresses();
    return out;
}

// -----------------------------------------------------------------------------
// Event buffers
// -----------------------------------------------------------------------------
struct HitBlock {   // tracking, trigger, TPC ionization
    bool keep = true;
    bool inOut = true;       // the ASCII format has entry/exit points (not for #TPCIonization)
    bool storeInOut = true;  // write them to the tree
    int n = 0;
    std::vector<std::string> det;
    std::vector<int> detId, ch, trackId, pid, origin;
    std::vector<float> e, t, beta, edep, x, y, z, xin, yin, zin, xout, yout, zout, px, py, pz;
    void clear() {
        n = 0;
        det.clear(); detId.clear(); ch.clear(); trackId.clear(); pid.clear(); origin.clear();
        for (auto *v : {&e, &t, &beta, &edep, &x, &y, &z, &xin, &yin, &zin, &xout, &yout, &zout, &px, &py, &pz}) v->clear();
    }
    void branch(TTree *tr, const std::string &p) {
        if (!keep) return;
        tr->Branch((p + "N").c_str(), &n);
        tr->Branch((p + "Det").c_str(), &det);
        tr->Branch((p + "DetId").c_str(), &detId);
        tr->Branch((p + "Ch").c_str(), &ch);
        tr->Branch((p + "TrackId").c_str(), &trackId);
        tr->Branch((p + "PID").c_str(), &pid);
        tr->Branch((p + "E").c_str(), &e);
        tr->Branch((p + "T").c_str(), &t);
        tr->Branch((p + "Beta").c_str(), &beta);
        tr->Branch((p + "Edep").c_str(), &edep);
        tr->Branch((p + "X").c_str(), &x);
        tr->Branch((p + "Y").c_str(), &y);
        tr->Branch((p + "Z").c_str(), &z);
        if (inOut && storeInOut) {
            tr->Branch((p + "Xin").c_str(), &xin);
            tr->Branch((p + "Yin").c_str(), &yin);
            tr->Branch((p + "Zin").c_str(), &zin);
            tr->Branch((p + "Xout").c_str(), &xout);
            tr->Branch((p + "Yout").c_str(), &yout);
            tr->Branch((p + "Zout").c_str(), &zout);
        }
        tr->Branch((p + "Px").c_str(), &px);
        tr->Branch((p + "Py").c_str(), &py);
        tr->Branch((p + "Pz").c_str(), &pz);
        tr->Branch((p + "Origin").c_str(), &origin);
    }
};

struct CaloBlock {
    int n = 0;
    std::vector<std::string> det;
    std::vector<int> calo, cell, trackId, pid, origin;
    std::vector<float> cx, cy, cz, edep, t, e, beta, hx, hy, hz, px, py, pz;
    float sumE[5] = {0, 0, 0, 0, 0};
    void clear() {
        n = 0;
        det.clear(); calo.clear(); cell.clear(); trackId.clear(); pid.clear(); origin.clear();
        for (auto *v : {&cx, &cy, &cz, &edep, &t, &e, &beta, &hx, &hy, &hz, &px, &py, &pz}) v->clear();
        std::fill(sumE, sumE + 5, 0.f);
    }
};

struct PadBlock {
    bool keep = true, waveforms = false;
    int n = 0;
    std::vector<std::string> det;
    std::vector<int> detId, ch, nSamples, peakSample;
    std::vector<float> t0, dt, x, y, z, baseline, noise, peak, minv, integral;
    std::vector<Short_t> amp;
    void clear() {
        n = 0;
        det.clear(); detId.clear(); ch.clear(); nSamples.clear(); peakSample.clear(); amp.clear();
        for (auto *v : {&t0, &dt, &x, &y, &z, &baseline, &noise, &peak, &minv, &integral}) v->clear();
    }
};

struct Trajectory { int id, parent, pid; double x, y, z, t, px, py, pz; };

// Calorimeter index from module/detector name and cell z (TGEANT PRM2022 geometry:
// ECAL1 at z = 11074 mm, HCAL1 12634, ECAL2 33252, HCAL2 35660; no ECAL0 in PRM 2022).
static int caloIndex(const std::string &name, double cellZ) {
    if (name.rfind("HCAL1", 0) == 0) return 3;
    if (name.rfind("HCAL2", 0) == 0) return 4;
    if (name.rfind("HCAL", 0) == 0) return cellZ < 20000. ? 3 : 4;
    if (cellZ < 5000.) return 0;
    if (cellZ < 20000.) return 1;
    if (cellZ < 34500.) return 2;
    return -1;
}

static bool closeRel(double a, double b, double tol, double &rel) {
    const double scale = std::max({std::fabs(a), std::fabs(b), 1e-300});
    const double d = std::fabs(a - b);
    rel = (d == 0.) ? 0. : d / scale;
    return d <= tol * scale + 1e-15;
}

// -----------------------------------------------------------------------------
static void usage(const char *a0) {
    std::cerr << "Usage: " << a0 << " -t file.tgeant.gz -i input_batch.root -o out.root\n"
              << "       [--runinfo-from file.root] [--settings settings.xml] [--tpc-waveforms]\n"
              << "       [--no-tracking] [--no-trigger] [--no-tpc-pads] [--no-hit-inout]\n"
              << "       [--rel-tol 2e-8]"
              << " [--max-events N] [--compression 505]\n";
}

int main(int argc, char **argv) {
    std::string tgFile, inFile, outFile, runInfoFrom, settingsFile;
    bool tpcWave = false, keepTrk = true, keepTrig = true, keepPads = true, keepInOut = true;
    double relTol = 2e-8;
    long long maxEvents = -1;
    int compression = 505;   // ZSTD level 5
    for (int k = 1; k < argc; ++k) {
        std::string a = argv[k];
        auto val = [&]() -> std::string {
            if (k + 1 >= argc) { usage(argv[0]); std::exit(2); }
            return argv[++k];
        };
        if (a == "-t") tgFile = val();
        else if (a == "-i") inFile = val();
        else if (a == "-o") outFile = val();
        else if (a == "--runinfo-from") runInfoFrom = val();
        else if (a == "--settings") settingsFile = val();
        else if (a == "--tpc-waveforms") tpcWave = true;
        else if (a == "--no-tracking") keepTrk = false;
        else if (a == "--no-trigger") keepTrig = false;
        else if (a == "--no-tpc-pads") keepPads = false;
        else if (a == "--no-hit-inout") keepInOut = false;
        else if (a == "--rel-tol") relTol = std::stod(val());
        else if (a == "--max-events") maxEvents = std::stoll(val());
        else if (a == "--compression") compression = std::stoi(val());
        else { usage(argv[0]); return 2; }
    }
    if (tgFile.empty() || inFile.empty() || outFile.empty()) { usage(argv[0]); return 2; }

    const auto tStart = std::chrono::steady_clock::now();

    // ---- input batch file ------------------------------------------------------
    std::unique_ptr<TFile> fin(TFile::Open(inFile.c_str(), "READ"));
    if (!fin || fin->IsZombie()) { std::cerr << "ERROR: cannot open input " << inFile << "\n"; return 1; }
    TTree *tin = dynamic_cast<TTree *>(fin->Get("Output"));
    if (!tin) { std::cerr << "ERROR: no tree 'Output' in " << inFile << "\n"; return 1; }
    bool hasId = false;
    std::vector<InputEvent> input;
    try { input = loadInput(tin, hasId); }
    catch (const std::exception &ex) { std::cerr << "ERROR: " << ex.what() << "\n"; return 1; }
    const Long64_t nIn = static_cast<Long64_t>(input.size());
    std::cout << "Input:  " << inFile << " (" << nIn << " entries, McMule identity "
              << (hasId ? "present" : "ABSENT -> using file name + entry") << ")\n";

    // Index sorted by px of the first outgoing particle for the tolerance search.
    std::vector<std::pair<double, Long64_t>> index;
    index.reserve(nIn);
    for (Long64_t k = 0; k < nIn; ++k) index.emplace_back(input[k].p.empty() ? 0. : input[k].p[0][0], k);
    std::sort(index.begin(), index.end());
    std::vector<int> useCount(nIn, 0);

    // ---- output file -----------------------------------------------------------
    {
        std::ifstream probe(outFile);
        if (probe.good()) { std::cerr << "ERROR: output exists, refusing to overwrite: " << outFile << "\n"; return 1; }
    }
    std::unique_ptr<TFile> fout(TFile::Open(outFile.c_str(), "CREATE", "", compression));
    if (!fout || fout->IsZombie()) { std::cerr << "ERROR: cannot create " << outFile << "\n"; return 1; }

    TTree *tr = new TTree("Events", "TGEANT events with matched McMule identity (see tgeant_to_root.cpp)");
    tr->SetAutoSave(0);

    int tgRun = -1, tgEvent = -1, trigMask = 0, fileIndex = 0, nMatchCand = 0;
    float tgProcTime = 0, matchMaxRelDiff = 0;
    std::string inputFileStr = inFile;
    Long64_t inputEntry = -1, mcmuleEventNumber = -1, inputEntryInFile = -1;
    bool matchUnique = false, hasMcmuleId = hasId;
    int mcmuleSeed = -1, sample = -1;
    double weight = NaN, generatorWeight = NaN;
    double vtxX = 0, vtxY = 0, vtxZ = 0, vtxT = 0;
    int generatorId = 0, beamPID = 0;
    double beamPx = 0, beamPy = 0, beamPz = 0, beamE = 0;
    int nOut = 0;
    std::vector<int> outPID, outTrackId;
    std::vector<double> outPx, outPy, outPz, outE, outM;
    double mcVtxX = NaN, mcVtxY = NaN, mcVtxZ = NaN, mcBeamE = NaN, mcBeamPx = NaN, mcBeamPy = NaN, mcBeamPz = NaN;
    int mcBeamPID = 0, nMc = 0;
    std::vector<int> mcPID;
    std::vector<double> mcE, mcPx, mcPy, mcPz;
    int nTraj = 0;
    std::vector<int> trajId, trajParent, trajPID, trajOrigin;
    std::vector<double> trajX, trajY, trajZ, trajT, trajPx, trajPy, trajPz;
    int nRich = 0, nPmt = 0;

    tr->Branch("tgRun", &tgRun);
    tr->Branch("tgEvent", &tgEvent);
    tr->Branch("tgProcTime", &tgProcTime);
    tr->Branch("trigMask", &trigMask);
    tr->Branch("fileIndex", &fileIndex);
    tr->Branch("inputFile", &inputFileStr);
    tr->Branch("inputEntry", &inputEntry);
    tr->Branch("nMatchCand", &nMatchCand);
    tr->Branch("matchUnique", &matchUnique);
    tr->Branch("matchMaxRelDiff", &matchMaxRelDiff);
    tr->Branch("hasMcmuleId", &hasMcmuleId);
    tr->Branch("mcmuleSeed", &mcmuleSeed);
    tr->Branch("mcmuleEventNumber", &mcmuleEventNumber);
    tr->Branch("sample", &sample);
    tr->Branch("weight", &weight);
    tr->Branch("generatorWeight", &generatorWeight);
    tr->Branch("inputEntryInFile", &inputEntryInFile);
    tr->Branch("vtxX", &vtxX);
    tr->Branch("vtxY", &vtxY);
    tr->Branch("vtxZ", &vtxZ);
    tr->Branch("vtxT", &vtxT);
    tr->Branch("generatorId", &generatorId);
    tr->Branch("beamPID", &beamPID);
    tr->Branch("beamPx", &beamPx);
    tr->Branch("beamPy", &beamPy);
    tr->Branch("beamPz", &beamPz);
    tr->Branch("beamE", &beamE);
    tr->Branch("nOut", &nOut);
    tr->Branch("outPID", &outPID);
    tr->Branch("outPx", &outPx);
    tr->Branch("outPy", &outPy);
    tr->Branch("outPz", &outPz);
    tr->Branch("outE", &outE);
    tr->Branch("outM", &outM);
    tr->Branch("outTrackId", &outTrackId);
    tr->Branch("mcVtxX", &mcVtxX);
    tr->Branch("mcVtxY", &mcVtxY);
    tr->Branch("mcVtxZ", &mcVtxZ);
    tr->Branch("mcBeamPID", &mcBeamPID);
    tr->Branch("mcBeamE", &mcBeamE);
    tr->Branch("mcBeamPx", &mcBeamPx);
    tr->Branch("mcBeamPy", &mcBeamPy);
    tr->Branch("mcBeamPz", &mcBeamPz);
    tr->Branch("nMc", &nMc);
    tr->Branch("mcPID", &mcPID);
    tr->Branch("mcE", &mcE);
    tr->Branch("mcPx", &mcPx);
    tr->Branch("mcPy", &mcPy);
    tr->Branch("mcPz", &mcPz);
    tr->Branch("nTraj", &nTraj);
    tr->Branch("trajId", &trajId);
    tr->Branch("trajParent", &trajParent);
    tr->Branch("trajPID", &trajPID);
    tr->Branch("trajX", &trajX);
    tr->Branch("trajY", &trajY);
    tr->Branch("trajZ", &trajZ);
    tr->Branch("trajT", &trajT);
    tr->Branch("trajPx", &trajPx);
    tr->Branch("trajPy", &trajPy);
    tr->Branch("trajPz", &trajPz);
    tr->Branch("trajOrigin", &trajOrigin);

    HitBlock trk, trig, tpi;
    trk.keep = keepTrk;
    trig.keep = keepTrig;
    tpi.inOut = false;
    trk.storeInOut = trig.storeInOut = keepInOut;
    trk.branch(tr, "trk");
    trig.branch(tr, "trig");
    CaloBlock cal;
    tr->Branch("calN", &cal.n);
    tr->Branch("calDet", &cal.det);
    tr->Branch("calCalo", &cal.calo);
    tr->Branch("calCell", &cal.cell);
    tr->Branch("calCellX", &cal.cx);
    tr->Branch("calCellY", &cal.cy);
    tr->Branch("calCellZ", &cal.cz);
    tr->Branch("calEdep", &cal.edep);
    tr->Branch("calTrackId", &cal.trackId);
    tr->Branch("calPID", &cal.pid);
    tr->Branch("calT", &cal.t);
    tr->Branch("calE", &cal.e);
    tr->Branch("calBeta", &cal.beta);
    tr->Branch("calHitX", &cal.hx);
    tr->Branch("calHitY", &cal.hy);
    tr->Branch("calHitZ", &cal.hz);
    tr->Branch("calPx", &cal.px);
    tr->Branch("calPy", &cal.py);
    tr->Branch("calPz", &cal.pz);
    tr->Branch("calOrigin", &cal.origin);
    tr->Branch("caloSumE", cal.sumE, "caloSumE[5]/F");
    tpi.branch(tr, "tpi");
    PadBlock pad;
    pad.keep = keepPads;
    pad.waveforms = tpcWave && keepPads;
    if (pad.keep) {
        tr->Branch("padN", &pad.n);
        tr->Branch("padDet", &pad.det);
        tr->Branch("padDetId", &pad.detId);
        tr->Branch("padCh", &pad.ch);
        tr->Branch("padT0", &pad.t0);
        tr->Branch("padDt", &pad.dt);
        tr->Branch("padX", &pad.x);
        tr->Branch("padY", &pad.y);
        tr->Branch("padZ", &pad.z);
        tr->Branch("padNSamples", &pad.nSamples);
        tr->Branch("padBaseline", &pad.baseline);
        tr->Branch("padNoise", &pad.noise);
        tr->Branch("padPeak", &pad.peak);
        tr->Branch("padPeakSample", &pad.peakSample);
        tr->Branch("padMin", &pad.minv);
        tr->Branch("padIntegral", &pad.integral);
        if (pad.waveforms) tr->Branch("padAmp", &pad.amp);
    }
    tr->Branch("nRich", &nRich);
    tr->Branch("nPmt", &nPmt);

    // ---- TGEANT run number from the file name ----------------------------------
    {
        std::smatch m;
        const std::string base = tgFile.substr(tgFile.find_last_of('/') + 1);
        if (std::regex_search(base, m, std::regex("_run([0-9]+)\\.tgeant(\\.gz)?$"))) tgRun = std::stoi(m[1]);
    }

    // ---- statistics ------------------------------------------------------------
    long long nEvents = 0, nMatched = 0, nUnique = 0, nAmbiguous = 0, nUnmatched = 0;
    long long firstEv = -1, lastEv = -1, nRichTotal = 0, nPmtTotal = 0;
    double maxRelDiffAll = 0;
    std::string host, startTime, errorMessage;
    double loadTime = NaN, totalRunTime = NaN;
    long long tgSeed = -1;
    bool sawProcessingTime = false, complete = false;
    Long64_t lastEntry = -1;
    std::vector<Short_t> tmpAmp;
    std::vector<int> tmpSort;

    // Hit parser shared by #TRACKING, #TRIGGER, #CALORIMETER (21 fields) and #TPCIonization (15 fields)
    auto parseHits = [&](Reader &r, int nh, HitBlock *hb, CaloBlock *cb) {
        for (int h = 0; h < nh; ++h) {
            std::string det = r.str();
            int detId = r.i(), ch = r.i(), tid = r.i(), pid = r.i();
            double e = r.d(), t = r.d(), beta = r.d(), edep = r.d();
            double x = r.d(), y = r.d(), z = r.d();
            double x1 = x, y1 = y, z1 = z, x2 = x, y2 = y, z2 = z;
            if (!hb || hb->inOut) { x1 = r.d(); y1 = r.d(); z1 = r.d(); x2 = r.d(); y2 = r.d(); z2 = r.d(); }
            double px = r.d(), py = r.d(), pz = r.d();
            if (cb) {
                // calorimeter: hitPos = first step of lowest-track-id particle, lastHit = cell center
                const int ci = caloIndex(det, z2);
                cb->det.push_back(det); cb->calo.push_back(ci); cb->cell.push_back(detId);
                cb->cx.push_back(x2); cb->cy.push_back(y2); cb->cz.push_back(z2);
                cb->edep.push_back(edep); cb->trackId.push_back(tid); cb->pid.push_back(pid);
                cb->t.push_back(t); cb->e.push_back(e); cb->beta.push_back(beta);
                cb->hx.push_back(x); cb->hy.push_back(y); cb->hz.push_back(z);
                cb->px.push_back(px); cb->py.push_back(py); cb->pz.push_back(pz);
                if (ci >= 0) cb->sumE[ci] += edep;
                ++cb->n;
            } else if (hb->keep) {
                hb->det.push_back(std::move(det)); hb->detId.push_back(detId); hb->ch.push_back(ch);
                hb->trackId.push_back(tid); hb->pid.push_back(pid);
                hb->e.push_back(e); hb->t.push_back(t); hb->beta.push_back(beta); hb->edep.push_back(edep);
                hb->x.push_back(x); hb->y.push_back(y); hb->z.push_back(z);
                if (hb->inOut && hb->storeInOut) {
                    hb->xin.push_back(x1); hb->yin.push_back(y1); hb->zin.push_back(z1);
                    hb->xout.push_back(x2); hb->yout.push_back(y2); hb->zout.push_back(z2);
                }
                hb->px.push_back(px); hb->py.push_back(py); hb->pz.push_back(pz);
                ++hb->n;
            }
        }
    };

    auto parsePads = [&](Reader &r, int np) {
        for (int h = 0; h < np; ++h) {
            std::string det = r.str();
            int detId = r.i(), ch = r.i();
            double t0 = r.d(), dt = r.d(), x = r.d(), y = r.d(), z = r.d();
            int ns = r.i();
            tmpAmp.resize(ns);
            for (int s = 0; s < ns; ++s) {
                const long v = toNum<long>(r.tok());
                tmpAmp[s] = static_cast<Short_t>(std::clamp<long>(v, -32768, 32767));
            }
            if (!pad.keep) continue;
            float base = 0, noise = 0, peak = 0, minv = 0, integ = 0;
            int ipk = -1;
            if (ns > 0) {
                tmpSort.assign(tmpAmp.begin(), tmpAmp.end());
                std::nth_element(tmpSort.begin(), tmpSort.begin() + ns / 2, tmpSort.end());
                base = tmpSort[ns / 2];
                int imin = 0;
                ipk = 0;
                for (int s = 1; s < ns; ++s) {
                    if (tmpAmp[s] > tmpAmp[ipk]) ipk = s;
                    if (tmpAmp[s] < tmpAmp[imin]) imin = s;
                }
                peak = tmpAmp[ipk] - base;
                minv = tmpAmp[imin] - base;
                const int lo = std::max(0, ipk - 50), hi = std::min(ns - 1, ipk + 60);
                double s2 = 0, si = 0;
                int nn = 0;
                for (int s = 0; s < ns; ++s) {
                    const double d = tmpAmp[s] - base;
                    if (s >= lo && s <= hi) si += d;
                    else { s2 += d * d; ++nn; }
                }
                integ = si;
                noise = nn > 0 ? std::round(10. * std::sqrt(s2 / nn)) / 10. : 0.f;
            }
            pad.det.push_back(std::move(det)); pad.detId.push_back(detId); pad.ch.push_back(ch);
            pad.t0.push_back(t0); pad.dt.push_back(dt); pad.x.push_back(x); pad.y.push_back(y); pad.z.push_back(z);
            pad.nSamples.push_back(ns); pad.baseline.push_back(base); pad.noise.push_back(noise);
            pad.peak.push_back(peak); pad.peakSample.push_back(ipk);
            pad.minv.push_back(minv); pad.integral.push_back(integ);
            if (pad.waveforms) pad.amp.insert(pad.amp.end(), tmpAmp.begin(), tmpAmp.end());
            ++pad.n;
        }
    };

    std::vector<Trajectory> trajs;
    std::unordered_map<int, int> trajIdx;

    auto clearEvent = [&]() {
        outPID.clear(); outTrackId.clear(); outPx.clear(); outPy.clear(); outPz.clear(); outE.clear(); outM.clear();
        mcPID.clear(); mcE.clear(); mcPx.clear(); mcPy.clear(); mcPz.clear();
        trajId.clear(); trajParent.clear(); trajPID.clear(); trajOrigin.clear();
        trajX.clear(); trajY.clear(); trajZ.clear(); trajT.clear(); trajPx.clear(); trajPy.clear(); trajPz.clear();
        trk.clear(); trig.clear(); tpi.clear(); cal.clear(); pad.clear();
        trajs.clear(); trajIdx.clear();
        nOut = nMc = nTraj = nRich = nPmt = 0;
    };

    // Completes one event: origin of tracks, matching, fill.
    auto finishEvent = [&]() {
        // -- vertex particles: parentId == 1 and start == vertex (TGEANT's own criterion, float compare)
        outTrackId.assign(nOut, -1);
        std::unordered_map<int, int> vertexTrack;   // trackId -> out index
        for (const auto &tj : trajs) {
            if (tj.parent != 1) continue;
            if ((float)tj.x != (float)vtxX || (float)tj.y != (float)vtxY || (float)tj.z != (float)vtxZ) continue;
            int best = -1;
            double bestD = 1e300;
            for (int k = 0; k < nOut; ++k) {
                if (outPID[k] != tj.pid || outTrackId[k] >= 0) continue;
                const double d = std::fabs(outPx[k] * 1e3 - tj.px) + std::fabs(outPy[k] * 1e3 - tj.py) +
                                 std::fabs(outPz[k] * 1e3 - tj.pz);
                if (d < bestD) { bestD = d; best = k; }
            }
            if (best >= 0 && bestD <= 1e-5 * std::fabs(outE[best] * 1e3) + 1e-6) {
                outTrackId[best] = tj.id;
                vertexTrack[tj.id] = best;
            }
        }
        // -- origin of every trajectory (memoized walk up the parent chain)
        std::unordered_map<int, int> originCache;
        auto origin = [&](int id) -> int {
            std::vector<int> chain;
            int cur = id, res = -3;
            for (int guard = 0; guard < 100000; ++guard) {
                auto c = originCache.find(cur);
                if (c != originCache.end()) { res = c->second; break; }
                auto v = vertexTrack.find(cur);
                if (v != vertexTrack.end()) { res = v->second; break; }
                auto it = trajIdx.find(cur);
                if (it == trajIdx.end()) { res = -3; break; }
                chain.push_back(cur);
                const int par = trajs[it->second].parent;
                if (par == 0) { res = (cur == 1) ? -1 : -2; break; }
                cur = par;
            }
            for (int c : chain) originCache[c] = res;
            originCache[id] = res;
            return res;
        };
        for (const auto &tj : trajs) trajOrigin.push_back(origin(tj.id));
        for (HitBlock *hb : {&trk, &trig, &tpi})
            for (int k = 0; k < hb->n; ++k) hb->origin.push_back(origin(hb->trackId[k]));
        for (int k = 0; k < cal.n; ++k) cal.origin.push_back(origin(cal.trackId[k]));

        // -- match to the input entry
        inputEntry = -1; nMatchCand = 0; matchUnique = false; matchMaxRelDiff = NaN;
        mcmuleSeed = -1; mcmuleEventNumber = -1; sample = -1; weight = NaN; generatorWeight = NaN;
        inputEntryInFile = -1;
        mcVtxX = mcVtxY = mcVtxZ = mcBeamE = mcBeamPx = mcBeamPy = mcBeamPz = NaN;
        mcBeamPID = 0;
        std::vector<std::pair<Long64_t, double>> cands;
        if (nOut > 0) {
            const double key = outPx[0];
            const double w = relTol * std::fabs(key) + 1e-15;
            auto it = std::lower_bound(index.begin(), index.end(), std::make_pair(key - w, Long64_t(-1)));
            for (; it != index.end() && it->first <= key + w; ++it) {
                const InputEvent &ie = input[it->second];
                if ((int)ie.pid.size() != nOut) continue;
                bool ok = true;
                double worst = 0, rel = 0;
                for (int k = 0; k < nOut && ok; ++k) {
                    if (ie.pid[k] != outPID[k]) { ok = false; break; }
                    const double o[4] = {outPx[k], outPy[k], outPz[k], outE[k]};
                    for (int c = 0; c < 4 && ok; ++c) {
                        ok = closeRel(o[c], ie.p[k][c], relTol, rel);
                        worst = std::max(worst, rel);
                    }
                }
                if (ok) cands.emplace_back(it->second, worst);
            }
        }
        nMatchCand = static_cast<int>(cands.size());
        if (!cands.empty()) {
            // TGEANT reads sequentially: prefer the first candidate after the previous match
            size_t best = 0;
            Long64_t bestDist = std::numeric_limits<Long64_t>::max();
            for (size_t c = 0; c < cands.size(); ++c) {
                const Long64_t dist = ((cands[c].first - lastEntry - 1) % nIn + nIn) % nIn;
                if (dist < bestDist) { bestDist = dist; best = c; }
            }
            inputEntry = cands[best].first;
            matchMaxRelDiff = cands[best].second;
            maxRelDiffAll = std::max(maxRelDiffAll, cands[best].second);
            matchUnique = cands.size() == 1;
            lastEntry = inputEntry;
            ++useCount[inputEntry];
            const InputEvent &ie = input[inputEntry];
            mcmuleSeed = ie.seed; mcmuleEventNumber = ie.nev; sample = ie.sample;
            weight = ie.weight; generatorWeight = ie.generatorWeight; inputEntryInFile = ie.entryInFile;
            mcVtxX = ie.vx; mcVtxY = ie.vy; mcVtxZ = ie.vz;
            mcBeamPID = ie.beamPID; mcBeamE = ie.beamE; mcBeamPx = ie.bpx; mcBeamPy = ie.bpy; mcBeamPz = ie.bpz;
            nMc = static_cast<int>(ie.pid.size());
            for (int k = 0; k < nMc; ++k) {
                mcPID.push_back(ie.pid[k]);
                mcPx.push_back(ie.p[k][0]); mcPy.push_back(ie.p[k][1]); mcPz.push_back(ie.p[k][2]); mcE.push_back(ie.p[k][3]);
            }
            ++nMatched;
            if (matchUnique) ++nUnique; else ++nAmbiguous;
        } else {
            ++nUnmatched;
            if (nUnmatched <= 10)
                std::cerr << "WARNING: TGEANT event " << tgEvent << " has no matching input entry\n";
        }
        if (nMatchCand > 1 && nAmbiguous <= 10)
            std::cerr << "WARNING: TGEANT event " << tgEvent << " matches " << nMatchCand
                      << " input entries; chose entry " << inputEntry << " (sequential order)\n";
        nRichTotal += nRich;
        nPmtTotal += nPmt;
        tr->Fill();
        ++nEvents;
        if (firstEv < 0) firstEv = tgEvent;
        lastEv = tgEvent;
    };

    // ---- parse the ASCII file ------------------------------------------------------
    std::cout << "TGEANT: " << tgFile << "\n";
    GzTokenizer tokz(tgFile);
    Reader r(tokz);
    bool inEvent = false;
    try {
        std::string_view kw;
        while (tokz.next(kw)) {
            if (kw.empty()) continue;
            if (kw[0] == '*') {
                std::string rest = tokz.restOfLine();
                if (kw == "*TIME") startTime = rest.substr(rest.find_first_not_of(' ') == std::string::npos ? 0 : rest.find_first_not_of(' '));
                else if (kw == "*HOST") host = rest.substr(rest.find_first_not_of(' ') == std::string::npos ? 0 : rest.find_first_not_of(' '));
                continue;
            }
            if (kw == "#EVENT") {
                if (inEvent) throw FormatError("#EVENT without #EVENT_END");
                if (maxEvents >= 0 && nEvents >= maxEvents) break;
                clearEvent();
                inEvent = true;
                tgEvent = r.i();
                tgProcTime = static_cast<float>(r.d());
                trigMask = r.i();
            } else if (kw == "#BEAMDATA") {
                if (!inEvent) throw FormatError("#BEAMDATA outside event");
                vtxX = r.d(); vtxY = r.d(); vtxZ = r.d(); vtxT = r.d();
                generatorId = r.i();
                for (int k = 0; k < 6; ++k) r.d();   // aux, x_bj, y, w2, q2, nu (0 for ROOTFile)
                for (int k = 0; k < 20; ++k) r.d();  // uservar
                if (generatorId != 1) for (int k = 0; k < 84; ++k) r.d();  // lst, parl, cut
                const int nb = r.i();
                for (int b = 0; b < nb; ++b) {
                    int k5[5];
                    double p5[5];
                    for (int &v : k5) v = r.i();
                    for (double &v : p5) v = r.d();
                    if (b == 0) {
                        beamPID = k5[1]; beamPx = p5[0]; beamPy = p5[1]; beamPz = p5[2]; beamE = p5[3];
                    } else {
                        outPID.push_back(k5[1]); outPx.push_back(p5[0]); outPy.push_back(p5[1]);
                        outPz.push_back(p5[2]); outE.push_back(p5[3]); outM.push_back(p5[4]);
                    }
                }
                nOut = static_cast<int>(outPID.size());
                const int nt = r.i();
                for (int k = 0; k < nt; ++k) {
                    Trajectory tj;
                    tj.id = r.i(); tj.parent = r.i(); tj.pid = r.i();
                    tj.x = r.d(); tj.y = r.d(); tj.z = r.d(); tj.t = r.d();
                    tj.px = r.d(); tj.py = r.d(); tj.pz = r.d();
                    trajIdx[tj.id] = static_cast<int>(trajs.size());
                    trajs.push_back(tj);
                    trajId.push_back(tj.id); trajParent.push_back(tj.parent); trajPID.push_back(tj.pid);
                    trajX.push_back(tj.x); trajY.push_back(tj.y); trajZ.push_back(tj.z); trajT.push_back(tj.t);
                    trajPx.push_back(tj.px); trajPy.push_back(tj.py); trajPz.push_back(tj.pz);
                }
                nTraj = nt;
                if (generatorId == 1) {   // PYTHIA block (never written for ROOTFile input)
                    for (int k = 0; k < 2 + 500 + 160 + 200 + 4 * 200; ++k) r.tok();
                }
            } else if (kw == "#TRACKING") {
                parseHits(r, r.i(), &trk, nullptr);
            } else if (kw == "#TRIGGER") {
                parseHits(r, r.i(), &trig, nullptr);
            } else if (kw == "#CALORIMETER") {
                parseHits(r, r.i(), nullptr, &cal);
            } else if (kw == "#TPCIonization") {
                parseHits(r, r.i(), &tpi, nullptr);
            } else if (kw == "#TPCPadHit") {
                parsePads(r, r.i());
            } else if (kw == "#RICH") {
                const int n = r.i();
                for (int k = 0; k < n * 17; ++k) r.tok();
                nRich += n;
            } else if (kw == "#PMT") {
                const int n = r.i();
                for (int k = 0; k < n; ++k) {
                    for (int j = 0; j < 5; ++j) r.tok();
                    const int nsPerBin = r.i(), window = r.i();
                    const int nd = nsPerBin > 0 ? window / nsPerBin : 0;
                    for (int j = 0; j < nd; ++j) r.tok();
                }
                nPmt += n;
            } else if (kw == "#EVENT_END") {
                if (!inEvent) throw FormatError("#EVENT_END without #EVENT");
                finishEvent();
                inEvent = false;
            } else if (kw == "#PROCESSING_TIME") {
                loadTime = r.d(); totalRunTime = r.d(); tgSeed = r.l();
                sawProcessingTime = true;
            } else {
                throw FormatError("unknown keyword '" + std::string(kw) + "'");
            }
        }
    } catch (const FormatError &ex) {
        errorMessage = ex.what();
        std::cerr << "WARNING: stopped reading after " << nEvents << " complete events: " << ex.what()
                  << (inEvent ? " (last, incomplete event dropped)" : "") << "\n";
    }
    if (tokz.gzError()) {
        if (errorMessage.empty()) errorMessage = "gzip read error (truncated file?)";
        std::cerr << "WARNING: gzip read error\n";
    }
    if (inEvent && errorMessage.empty() && maxEvents < 0) errorMessage = "file ends inside an event";
    complete = sawProcessingTime && errorMessage.empty() && !inEvent;
    if (maxEvents >= 0 && nEvents >= maxEvents) complete = false;

    // ---- FileInfo ------------------------------------------------------------------
    long long nInputUsed = 0, nInputUsedMultiple = 0;
    for (int c : useCount) { if (c > 0) ++nInputUsed; if (c > 1) ++nInputUsedMultiple; }
    const double convSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
    {
        TTree *fi = new TTree("FileInfo", "one entry per converted TGEANT file");
        std::string sTg = tgFile, sIn = inFile, sRunInfo = runInfoFrom, sSettings = settingsFile,
                    sVersion = CONVERTER_VERSION, sErr = errorMessage;
        long long nInL = nIn, nEventGaps = (nEvents > 0) ? (lastEv - firstEv + 1 - nEvents) : 0;
        bool bHasId = hasId, bWave = pad.waveforms, bTrk = keepTrk, bTrig = keepTrig, bPads = keepPads, bInOut = keepInOut;
        double tol = relTol;
        fi->Branch("fileIndex", &fileIndex);
        fi->Branch("tgeantFile", &sTg);
        fi->Branch("inputFile", &sIn);
        fi->Branch("runInfoFrom", &sRunInfo);
        fi->Branch("settingsFile", &sSettings);
        fi->Branch("tgRun", &tgRun);
        fi->Branch("host", &host);
        fi->Branch("startTime", &startTime);
        fi->Branch("tgSeed", &tgSeed);
        fi->Branch("tgLoadTime", &loadTime);
        fi->Branch("tgTotalRunTime", &totalRunTime);
        fi->Branch("complete", &complete);
        fi->Branch("errorMessage", &sErr);
        fi->Branch("nEvents", &nEvents);
        fi->Branch("firstEventNumber", &firstEv);
        fi->Branch("lastEventNumber", &lastEv);
        fi->Branch("nEventNumberGaps", &nEventGaps);
        fi->Branch("nMatched", &nMatched);
        fi->Branch("nUnique", &nUnique);
        fi->Branch("nAmbiguous", &nAmbiguous);
        fi->Branch("nUnmatched", &nUnmatched);
        fi->Branch("maxRelDiff", &maxRelDiffAll);
        fi->Branch("nInputEntries", &nInL);
        fi->Branch("nInputUsed", &nInputUsed);
        fi->Branch("nInputUsedMultiple", &nInputUsedMultiple);
        fi->Branch("hasMcmuleId", &bHasId);
        fi->Branch("relTol", &tol);
        fi->Branch("keptTracking", &bTrk);
        fi->Branch("keptTrigger", &bTrig);
        fi->Branch("keptTpcPads", &bPads);
        fi->Branch("keptHitInOut", &bInOut);
        fi->Branch("tpcWaveforms", &bWave);
        fi->Branch("nRichTotal", &nRichTotal);
        fi->Branch("nPmtTotal", &nPmtTotal);
        fi->Branch("converter", &sVersion);
        fi->Branch("conversionSeconds", const_cast<double *>(&convSeconds));
        fi->Fill();
    }
    // ---- InputEntries --------------------------------------------------------------
    {
        TTree *ti = new TTree("InputEntries", "one entry per input entry: how often TGEANT saved it");
        Long64_t entry = 0, nev = -1, eif = -1;
        int nUsed = 0, seed = -1, smp = -1;
        double w = NaN, gw = NaN;
        ti->Branch("fileIndex", &fileIndex);
        ti->Branch("inputEntry", &entry);
        ti->Branch("nTgeantEvents", &nUsed);
        ti->Branch("mcmuleSeed", &seed);
        ti->Branch("mcmuleEventNumber", &nev);
        ti->Branch("sample", &smp);
        ti->Branch("weight", &w);
        ti->Branch("generatorWeight", &gw);
        ti->Branch("inputEntryInFile", &eif);
        for (Long64_t k = 0; k < nIn; ++k) {
            entry = k; nUsed = useCount[k];
            seed = input[k].seed; nev = input[k].nev; smp = input[k].sample;
            w = input[k].weight; gw = input[k].generatorWeight; eif = input[k].entryInFile;
            ti->Fill();
        }
    }
    // ---- copy RunInfo / BatchInfo unchanged ------------------------------------------
    auto copyTree = [&](TFile *src, const char *name) -> bool {
        TTree *t = src ? dynamic_cast<TTree *>(src->Get(name)) : nullptr;
        if (!t) return false;
        fout->cd();
        TTree *c = t->CloneTree(-1, "fast");
        c->Write();
        return true;
    };
    bool haveRunInfo = copyTree(fin.get(), "RunInfo");
    if (!haveRunInfo && !runInfoFrom.empty()) {
        std::unique_ptr<TFile> fr(TFile::Open(runInfoFrom.c_str(), "READ"));
        haveRunInfo = copyTree(fr.get(), "RunInfo");
        if (!haveRunInfo) std::cerr << "WARNING: no RunInfo in " << runInfoFrom << "\n";
    }
    const bool haveBatchInfo = copyTree(fin.get(), "BatchInfo");
    if (!settingsFile.empty()) {
        std::ifstream sf(settingsFile);
        if (sf) {
            std::stringstream ss;
            ss << sf.rdbuf();
            fout->cd();
            TObjString(ss.str().c_str()).Write("TGEANTSettings");
        } else std::cerr << "WARNING: cannot read settings file " << settingsFile << "\n";
    }

    fout->cd();
    fout->Write(nullptr, TObject::kOverwrite);
    fout->Close();

    // ---- summary ---------------------------------------------------------------------
    std::cout << "Output: " << outFile << "\n"
              << "  TGEANT events: " << nEvents << " (event numbers " << firstEv << ".." << lastEv << ")"
              << (complete ? "" : "  [INCOMPLETE: " + (errorMessage.empty() ? std::string("no #PROCESSING_TIME or --max-events") : errorMessage) + "]") << "\n"
              << "  matched: " << nMatched << " (unique " << nUnique << ", ambiguous " << nAmbiguous << "), unmatched: "
              << nUnmatched << ", max rel. diff " << maxRelDiffAll << "\n"
              << "  input entries used: " << nInputUsed << " / " << nIn << " (used more than once: "
              << nInputUsedMultiple << ")\n"
              << "  RunInfo " << (haveRunInfo ? "copied" : "absent") << ", BatchInfo "
              << (haveBatchInfo ? "copied" : "absent") << "\n"
              << "  conversion time: " << convSeconds << " s\n";
    // exit code: 0 ok; 3 some events unmatched; 4 TGEANT file incomplete or unreadable
    // (job still running or crashed; the output holds all complete events read so far)
    if (!complete && maxEvents < 0) return 4;
    return nUnmatched > 0 ? 3 : 0;
}
