#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <memory>
#include "TFile.h"
#include "TTree.h"
#include "TLorentzVector.h"

struct Particle {

    int pid = 0;
    int status = 0;

    double px = 0.0;
    double py = 0.0;
    double pz = 0.0;
    double energy = 0.0;
};


// --------------------------------------------------
// Run header of the McMule LHE file (everything before the first <event>):
// pieces, flavour, parameters (MeV units as written by McMule), the <init>
// block (XSECUP etc.) and the generator git revision. Stored in "RunInfo".
// --------------------------------------------------
struct RunHeader {
    std::string pieces;      // e.g. "mp2mpNLO0 mp2mpR"
    std::string flavour;     // e.g. "mu-p"
    std::string parameters;  // "name=value; ..." as written by McMule
    std::string gitrev;
    double s = -1.0;         // MeV^2
    double xsecup = -1.0;    // <init>: XSECUP, XERRUP, XMAXUP (McMule weight units, MeV^-2)
    double xerrup = -1.0;
    double xmaxup = -1.0;
};

static std::string between(const std::string &line, const std::string &open, const std::string &close) {
    const size_t a = line.find(open);
    if (a == std::string::npos) return "";
    const size_t b = line.find(close, a + open.size());
    if (b == std::string::npos) return "";
    return line.substr(a + open.size(), b - a - open.size());
}

static std::string trim(const std::string &x) {
    const size_t a = x.find_first_not_of(" \t");
    if (a == std::string::npos) return "";
    return x.substr(a, x.find_last_not_of(" \t") - a + 1);
}

RunHeader readHeader(const std::string &inputFile) {
    std::ifstream file(inputFile);
    if (!file.is_open())
        throw std::runtime_error("Cannot open input file: " + inputFile);
    RunHeader h;
    std::string line;
    int initLine = -1;
    while (std::getline(file, line)) {
        if (line.find("<event") != std::string::npos) break;
        const std::string piece = between(line, "<piece>", "</piece>");
        if (!piece.empty()) h.pieces += (h.pieces.empty() ? "" : " ") + trim(piece);
        const std::string fl = between(line, "<flavour>", "</flavour>");
        if (!fl.empty()) h.flavour = trim(fl);
        const std::string name = between(line, "<name>", "</name>");
        if (!name.empty()) {
            const std::string val = trim(between(line, "<value>", "</value>"));
            h.parameters += (h.parameters.empty() ? "" : "; ") + trim(name) + "=" + val;
            if (trim(name) == "s") h.s = std::stod(val);
        }
        const std::string rev = between(line, "gitrev=\"", "\"");
        if (!rev.empty()) h.gitrev = rev;
        if (line.find("<init>") != std::string::npos) { initLine = 0; continue; }
        if (initLine >= 0) {
            ++initLine;
            if (initLine == 2) {               // second <init> line: XSECUP XERRUP XMAXUP LPRUP
                std::stringstream ss(line);
                ss >> h.xsecup >> h.xerrup >> h.xmaxup;
            }
            if (line.find("</init>") != std::string::npos) initLine = -1;
        }
    }
    return h;
}


bool readEvent(
    std::ifstream &file,

    double &weight,
    long long &eventNumber,   // McMule <event nev="..."> attribute (-1 if absent)

    int &beamPID,
    double &beamEnergy,

    double &beamMomentumX,
    double &beamMomentumY,
    double &beamMomentumZ,

    std::vector<int> &scatteredPID,
    std::vector<double> &scatteredEnergy,

    std::vector<double> &scatteredMomentumX,
    std::vector<double> &scatteredMomentumY,
    std::vector<double> &scatteredMomentumZ
) {

    std::string line;

    // --------------------------------------------------
    // Find next <event> block
    // --------------------------------------------------

    bool foundEvent = false;

    while (std::getline(file, line)) {

        if (line.find("<event") != std::string::npos &&
            line.find("</event") == std::string::npos) {

            foundEvent = true;
            break;
        }
    }

    if (!foundEvent)
        return false;

    // McMule event counter, unique within one generator run (with its seed:
    // unique event identity that is carried through TGEANT and PHAST)
    {
        const std::string nev = between(line, "nev=\"", "\"");
        eventNumber = nev.empty() ? -1 : std::stoll(nev);
    }


    // --------------------------------------------------
    // Read event header
    // --------------------------------------------------

    if (!std::getline(file, line)) {
        throw std::runtime_error(
            "Unexpected end of file while reading event header."
        );
    }

    std::stringstream header(line);

    int nParticles = 0;
    int idprup = 0;

    double scale = 0.0;
    double alphaEM = 0.0;
    double alphaS = 0.0;

    if (!(header
        >> nParticles
        >> idprup
        >> weight
        >> scale
        >> alphaEM
        >> alphaS)) {

        throw std::runtime_error(
            "Could not parse LHE event header:\n" + line
        );
    }


    // --------------------------------------------------
    // Read particles
    // --------------------------------------------------

    std::vector<Particle> particles;
    particles.reserve(nParticles);

    for (int i = 0; i < nParticles; ++i) {

        if (!std::getline(file, line)) {
            throw std::runtime_error(
                "Unexpected end of file while reading particle."
            );
        }

        std::stringstream ss(line);

        Particle p;

        int mother1 = 0;
        int mother2 = 0;
        int color1 = 0;
        int color2 = 0;

        double mass = 0.0;
        double lifetime = 0.0;
        double spin = 0.0;

        if (!(ss
            >> p.pid
            >> p.status
            >> mother1
            >> mother2
            >> color1
            >> color2
            >> p.px
            >> p.py
            >> p.pz
            >> p.energy
            >> mass
            >> lifetime
            >> spin)) {

            throw std::runtime_error(
                "Could not parse LHE particle line:\n" + line
            );
        }


        // McMule photon convention
        if (p.pid == 0)
            p.pid = 22;

        particles.push_back(p);
    }


    // --------------------------------------------------
    // Move to end of event
    // --------------------------------------------------

    bool foundEventEnd = false;

    while (std::getline(file, line)) {

        if (line.find("</event>") != std::string::npos) {
            foundEventEnd = true;
            break;
        }
    }

    if (!foundEventEnd) {
        throw std::runtime_error(
            "Could not find </event>."
        );
    }


    // --------------------------------------------------
    // Reset output variables
    // --------------------------------------------------

    beamPID = 0;

    beamEnergy = 0.0;

    beamMomentumX = 0.0;
    beamMomentumY = 0.0;
    beamMomentumZ = 0.0;

    scatteredPID.clear();
    scatteredEnergy.clear();

    scatteredMomentumX.clear();
    scatteredMomentumY.clear();
    scatteredMomentumZ.clear();


    // --------------------------------------------------
    // Identify incoming muon and final-state particles
    // --------------------------------------------------

    bool foundBeam = false;

    for (const auto &p : particles) {

        // incoming muon
        if (p.status == -1 &&
            std::abs(p.pid) == 13) {

            if (foundBeam) {
                throw std::runtime_error(
                    "More than one incoming muon found in event."
                );
            }

            beamPID = p.pid;

            beamEnergy = p.energy;

            beamMomentumX = p.px;
            beamMomentumY = p.py;
            beamMomentumZ = p.pz;

            foundBeam = true;
        }


        // final-state particles
        if (p.status == 1) {

            scatteredPID.push_back(p.pid);

            scatteredEnergy.push_back(p.energy);

            scatteredMomentumX.push_back(p.px);
            scatteredMomentumY.push_back(p.py);
            scatteredMomentumZ.push_back(p.pz);
        }
    }


    if (!foundBeam) {
        throw std::runtime_error(
            "No incoming muon found in event."
        );
    }


    return true;
}


double findMaxWeight(
    const std::string &inputFile,
    long long &totalEvents,
    long long &negativeEvents,
    double &sumW,       // sum of McMule weights      (mean -> cross section)
    double &sumAbsW,    // sum of |weights|
    double &sumW2       // sum of weights^2          (-> statistical error)
) {

    std::ifstream file(inputFile);

    if (!file.is_open()) {
        throw std::runtime_error(
            "Cannot open input file: " + inputFile
        );
    }


    double maxWeight = 0.0;
    double weight = 0.0;
    long long eventNumber = -1;

    int beamPID = 0;

    double beamEnergy = 0.0;

    double beamMomentumX = 0.0;
    double beamMomentumY = 0.0;
    double beamMomentumZ = 0.0;

    std::vector<int> scatteredPID;
    std::vector<double> scatteredEnergy;

    std::vector<double> scatteredMomentumX;
    std::vector<double> scatteredMomentumY;
    std::vector<double> scatteredMomentumZ;


    totalEvents = 0;
    negativeEvents = 0;
    sumW = sumAbsW = sumW2 = 0.0;


    while (readEvent(
        file,
        weight,
        eventNumber,
        beamPID,
        beamEnergy,
        beamMomentumX,
        beamMomentumY,
        beamMomentumZ,
        scatteredPID,
        scatteredEnergy,
        scatteredMomentumX,
        scatteredMomentumY,
        scatteredMomentumZ
    )) {

        ++totalEvents;

        if (!std::isfinite(weight)) {
            throw std::runtime_error(
                "Non-finite event weight encountered."
            );
        }

        if (weight < 0.0)
            ++negativeEvents;

        sumW += weight;
        sumAbsW += std::abs(weight);
        sumW2 += weight * weight;

        // Maximum of |weight| over ALL events: positive and negative events
        // must be unweighted with the same reference weight, otherwise
        // N(positive) - N(negative) is no longer proportional to sigma.
        maxWeight = std::max(maxWeight, std::abs(weight));
    }


    return maxWeight;
}


int main(int argc, char **argv) {

    try {

        // ==================================================
        // Beam / frame definition
        // ==================================================

        const double Ebeam = 100.0;       // GeV
        const double mmu   = 0.105658375; // GeV
        const double mp    = 0.938272088; // GeV

        const double pbeam =
            std::sqrt(Ebeam * Ebeam - mmu * mmu);

        // Velocity of the CMS relative to the lab frame
        const double beta =
            pbeam / (Ebeam + mp);


        const std::string usage =
            "Usage: ./lhe_to_root input.lhe output.root\n"
            "                     [--weighted | --negative-output negative.root]\n"
            "                     [--seed N] [--xi X] [--photon-cut-mev E] [--sample K] [--label TEXT]\n"
            "  default           : CU input; accept/reject unweighting with |w|/max|w|,\n"
            "                      weight = 1; negative-weight events DROPPED (old behaviour)\n"
            "  --negative-output : CU input; same unweighting, accepted negative-weight\n"
            "                      events go to their own file (weight = -1) for a separate\n"
            "                      TGEANT sample that is SUBTRACTED in the analysis\n"
            "  --weighted        : N or C input; every event kept with its McMule\n"
            "                      weight (also negative), no second unweighting\n"
            "  metadata (stored in the tree RunInfo and per event):\n"
            "  --seed N          : McMule generation seed (default: parsed from gen-<mode>-1-<xi>-<seed>.lhe)\n"
            "  --xi X            : xi_c of the McMule integration (number, e.g. 1e-5)\n"
            "  --photon-cut-mev E: photon threshold epsilon of this sample in MeV (-1 = none/unknown)\n"
            "  --sample K        : integer sample id written to every event (see --label)\n"
            "  --label TEXT      : free text describing the sample, e.g. 'photon sample E>1MeV'\n";

        if (argc < 3) {
            std::cout << usage;
            return 1;
        }


        const std::string inputFile = argv[1];
        const std::string outputFile = argv[2];

        bool weightedMode = false;
        std::string negativeFile;
        int mcmuleSeed = -1;
        double xiCut = -1.0;
        double photonCutMeV = -1.0;
        int sampleId = 0;
        std::string sampleLabel;

        for (int i = 3; i < argc; ++i) {
            const std::string opt = argv[i];
            const bool hasValue = i + 1 < argc;
            if (opt == "--weighted") {
                weightedMode = true;
            } else if (opt == "--negative-output" && hasValue) {
                negativeFile = argv[++i];
            } else if (opt == "--seed" && hasValue) {
                mcmuleSeed = std::stoi(argv[++i]);
            } else if (opt == "--xi" && hasValue) {
                xiCut = std::stod(argv[++i]);
            } else if (opt == "--photon-cut-mev" && hasValue) {
                photonCutMeV = std::stod(argv[++i]);
            } else if (opt == "--sample" && hasValue) {
                sampleId = std::stoi(argv[++i]);
            } else if (opt == "--label" && hasValue) {
                sampleLabel = argv[++i];
            } else {
                std::cerr << "Unknown option: " << opt << "\n" << usage;
                return 1;
            }
        }

        if (weightedMode && !negativeFile.empty()) {
            std::cerr << "--weighted and --negative-output exclude each other.\n" << usage;
            return 1;
        }

        // seed from the standard file name gen-<mode>-1-<xi>-<seed>.lhe
        if (mcmuleSeed < 0) {
            std::string base = inputFile.substr(inputFile.find_last_of('/') + 1);
            const size_t dot = base.rfind(".lhe");
            const size_t dash = base.rfind('-');
            if (dot != std::string::npos && dash != std::string::npos && dash < dot) {
                try { mcmuleSeed = std::stoi(base.substr(dash + 1, dot - dash - 1)); }
                catch (...) { mcmuleSeed = -1; }
            }
        }
        std::cout << "McMule seed: " << mcmuleSeed << (mcmuleSeed < 0 ? " (unknown, pass --seed)" : "") << "\n";

        const bool splitNegative = !negativeFile.empty();

        if (splitNegative && negativeFile == outputFile) {
            std::cerr << "Negative output must differ from the main output.\n";
            return 1;
        }

        std::cout
            << "Mode: "
            << (weightedMode ? "weighted (keep McMule weights)"
                : splitNegative ? "unweighted (accept/reject, weight = +1), negative events -> "
                                  + negativeFile + " (weight = -1)"
                                : "unweighted (accept/reject, weight = 1), negative events dropped")
            << "\n";


        // ==================================================
        // Log file
        // ==================================================

        // log next to the output (was ./lhe_to_root.log, overwritten by every run)
        std::ofstream logFile(outputFile + ".log");

        if (!logFile.is_open()) {
            std::cerr << "Cannot open log file.\n";
            return 1;
        }


        // ==================================================
        // Random number generator
        // ==================================================

        // Reproducible, but different for every McMule run (was one fixed seed for all files)
        const unsigned long long seed = 123456789ULL + static_cast<unsigned long long>(std::max(mcmuleSeed, 0));

        std::mt19937_64 rng(seed);

        std::uniform_real_distribution<double> uniform(0.0, 1.0);


        // ==================================================
        // First pass: maximum positive weight
        // ==================================================

        long long totalEvents = 0;
        long long negativeEvents = 0;
        double sumW = 0.0, sumAbsW = 0.0, sumW2 = 0.0;

        const RunHeader header = readHeader(inputFile);

        const double maxWeight =
            findMaxWeight(
                inputFile,
                totalEvents,
                negativeEvents,
                sumW,
                sumAbsW,
                sumW2
            );

        // McMule weights are in MeV^-2; their mean converges to the cross section.
        // conv = pymule conversion MeV^-2 -> microbarn.
        const double CONV_UB = 389379365.556916;
        const double sigmaUb = totalEvents > 0 ? sumW / totalEvents * CONV_UB : 0.0;
        const double sigmaErrUb = totalEvents > 1
            ? std::sqrt(std::max(0.0, sumW2 / totalEvents - (sumW / totalEvents) * (sumW / totalEvents))
                        / (totalEvents - 1)) * CONV_UB
            : 0.0;
        std::cout << "Cross section of this file: " << sigmaUb << " +- " << sigmaErrUb << " ub\n";


        std::cout
            << "Total events: "
            << totalEvents
            << "\n";

        std::cout
            << "Negative events: "
            << negativeEvents
            << "\n";

        std::cout
            << "Maximum |weight|: "
            << maxWeight
            << "\n";

        std::cout
            << "CMS -> lab beta: "
            << beta
            << "\n";


        if (!weightedMode && maxWeight <= 0.0) {

            std::cerr
                << "Error: no non-zero event weights found.\n";

            return 1;
        }


        // ==================================================
        // Second pass
        // ==================================================

        std::ifstream lhe(inputFile);

        if (!lhe.is_open()) {

            std::cerr
                << "Cannot open "
                << inputFile
                << "\n";

            return 1;
        }


        // ==================================================
        // ROOT output
        // ==================================================

        TFile outfile(
            outputFile.c_str(),
            "RECREATE"
        );

        if (outfile.IsZombie()) {

            std::cerr
                << "Could not create ROOT file "
                << outputFile
                << "\n";

            return 1;
        }


        TTree tree(
            "Output",
            "McMule events"
        );


        // unweighted output weight
        double weight = 1.0;

        // original McMule weight
        double generatorWeight = 0.0;

        // event identity (unique: mcmuleSeed + mcmuleEventNumber) and sample id
        long long mcmuleEventNumber = -1;


        double vertexX = 0.0;
        double vertexY = 0.0;
        double vertexZ = -3200.0;


        int beamPID = 0;

        double beamEnergy = 0.0;

        double beamMomentumX = 0.0;
        double beamMomentumY = 0.0;
        double beamMomentumZ = 0.0;


        std::vector<int> scatteredPID;
        std::vector<double> scatteredEnergy;

        std::vector<double> scatteredMomentumX;
        std::vector<double> scatteredMomentumY;
        std::vector<double> scatteredMomentumZ;


        // ==================================================
        // ROOT branches
        // ==================================================

        tree.Branch(
            "weight",
            &weight
        );

        tree.Branch(
            "generatorWeight",
            &generatorWeight
        );

        tree.Branch("mcmuleSeed", &mcmuleSeed);
        tree.Branch("mcmuleEventNumber", &mcmuleEventNumber);
        tree.Branch("sample", &sampleId);


        tree.Branch("vertexX", &vertexX);
        tree.Branch("vertexY", &vertexY);
        tree.Branch("vertexZ", &vertexZ);


        tree.Branch("beamPID", &beamPID);

        tree.Branch(
            "beamEnergy",
            &beamEnergy
        );

        tree.Branch(
            "beamMomentumX",
            &beamMomentumX
        );

        tree.Branch(
            "beamMomentumY",
            &beamMomentumY
        );

        tree.Branch(
            "beamMomentumZ",
            &beamMomentumZ
        );


        tree.Branch(
            "scatteredPID",
            &scatteredPID
        );

        tree.Branch(
            "scatteredEnergy",
            &scatteredEnergy
        );

        tree.Branch(
            "scatteredMomentumX",
            &scatteredMomentumX
        );

        tree.Branch(
            "scatteredMomentumY",
            &scatteredMomentumY
        );

        tree.Branch(
            "scatteredMomentumZ",
            &scatteredMomentumZ
        );


        // ==================================================
        // Derived radiative-correction observables (lab frame)
        //
        // All quantities follow uniquely from the McMule
        // four-vectors. Photon quantities refer to the hardest
        // photon; they are set to NO_VALUE if there is none.
        // ECAL2 hit = straight-line projection of the photon from
        // the vertex to the ECAL2 plane (no magnetic field acts on
        // photons). Units: GeV, GeV^2, mrad, mm.
        // ==================================================

        const double NO_VALUE = -9999.0;

        // ECAL2 position from TGEANT share/prm_2022/alignment_prm.xml (mm)
        const double ecal2X = 450.0;
        const double ecal2Y = -3.968;
        const double ecal2Z = 33252.0;

        // ECAL2 active area and beam hole, relative to the ECAL2 position
        // (mm). Derived from the module map in TGEANT
        // share/dvcs_2016/calorimeter_dvcs2016.xml (the calorimeterInfo used
        // in settings_Mary_root.xml): 64 x 48 GAMS/RHGAMS/Shashlik modules
        // (pitch 38.3 mm) minus a 10 x 10 module beam hole. Module centres
        // x_rel = -1206.45 ... 1206.45, y_rel = -900.05 ... 900.05;
        // hole: x_rel = 19.15 ... 363.85, y_rel = -172.35 ... 172.35.
        // The hole sits at x_rel = 0 ... 383 mm (lab x = 450 ... 833 mm), where
        // the beam deflected by SM1/SM2 passes; TGEANT T4ECAL2.cc places the
        // inner hole frame at the same spot (+192 mm, +0.5 mm).
        const double ecal2HalfX = 1206.45 + 19.15;   // 1225.6 mm
        const double ecal2HalfY = 900.05 + 19.15;    // 919.2 mm
        const double ecal2HoleXMin = 19.15 - 19.15;  // 0 mm
        const double ecal2HoleXMax = 363.85 + 19.15; // 383 mm
        const double ecal2HoleHalfY = 172.35 + 19.15; // 191.5 mm

        // Entry number of the accepted event in THIS output file (not unique
        // across files). Links "Photons" to "Output" (BuildIndex("entryInFile")).
        Long64_t entryInFile = 0;

        int nPhotons = 0;
        int hasPhoton = 0;

        double photonEnergy = NO_VALUE;
        double photonTheta = NO_VALUE;        // mrad, w.r.t. z axis
        double photonPhi = NO_VALUE;          // rad
        double photonAngleToBeam = NO_VALUE;  // mrad, to incoming muon  (ISR-like if small)
        double photonAngleToMuon = NO_VALUE;  // mrad, to outgoing muon  (FSR-like if small)
        double photonECAL2X = NO_VALUE;       // mm, lab
        double photonECAL2Y = NO_VALUE;       // mm, lab
        double photonECAL2XRel = NO_VALUE;    // mm, relative to ECAL2 centre
        double photonECAL2YRel = NO_VALUE;    // mm, relative to ECAL2 centre
        int photonHitsECAL2 = 0;              // 1: photon line hits active ECAL2 modules
        int photonInECAL2Hole = 0;            // 1: photon line goes through the ECAL2 beam hole

        double muonTheta = NO_VALUE;          // mrad
        double Q2mu = NO_VALUE;               // -(k - k')^2
        double Q2p = NO_VALUE;                // -(P - P')^2 = 2 m_p T_p
        double protonKineticEnergy = NO_VALUE;
        double protonTheta = NO_VALUE;        // mrad
        double energyBalance = NO_VALUE;      // E_beam - E_mu' - T_p (= E_gamma)

        tree.Branch("entryInFile", &entryInFile);
        tree.Branch("nPhotons", &nPhotons);
        tree.Branch("hasPhoton", &hasPhoton);
        tree.Branch("photonEnergy", &photonEnergy);
        tree.Branch("photonTheta", &photonTheta);
        tree.Branch("photonPhi", &photonPhi);
        tree.Branch("photonAngleToBeam", &photonAngleToBeam);
        tree.Branch("photonAngleToMuon", &photonAngleToMuon);
        tree.Branch("photonECAL2X", &photonECAL2X);
        tree.Branch("photonECAL2Y", &photonECAL2Y);
        tree.Branch("photonECAL2XRel", &photonECAL2XRel);
        tree.Branch("photonECAL2YRel", &photonECAL2YRel);
        tree.Branch("photonHitsECAL2", &photonHitsECAL2);
        tree.Branch("photonInECAL2Hole", &photonInECAL2Hole);
        tree.Branch("muonTheta", &muonTheta);
        tree.Branch("Q2mu", &Q2mu);
        tree.Branch("Q2p", &Q2p);
        tree.Branch("protonKineticEnergy", &protonKineticEnergy);
        tree.Branch("protonTheta", &protonTheta);
        tree.Branch("energyBalance", &energyBalance);

        // ALL photons of the event as vectors (the scalar photon* branches above
        // are the hardest photon). Same quantities and units as above. Kept in
        // "Output" so that they survive split_root and reach every later step.
        std::vector<double> allPhotonEnergy, allPhotonTheta, allPhotonPhi;
        std::vector<double> allPhotonAngleToBeam, allPhotonAngleToMuon;
        std::vector<double> allPhotonECAL2X, allPhotonECAL2Y;
        std::vector<int> allPhotonHitsECAL2, allPhotonInECAL2Hole;
        tree.Branch("allPhotonEnergy", &allPhotonEnergy);
        tree.Branch("allPhotonTheta", &allPhotonTheta);
        tree.Branch("allPhotonPhi", &allPhotonPhi);
        tree.Branch("allPhotonAngleToBeam", &allPhotonAngleToBeam);
        tree.Branch("allPhotonAngleToMuon", &allPhotonAngleToMuon);
        tree.Branch("allPhotonECAL2X", &allPhotonECAL2X);
        tree.Branch("allPhotonECAL2Y", &allPhotonECAL2Y);
        tree.Branch("allPhotonHitsECAL2", &allPhotonHitsECAL2);
        tree.Branch("allPhotonInECAL2Hole", &allPhotonInECAL2Hole);


        // Separate small tree: one entry per photon.
        // Link back to "Output" via entryInFile
        // (e.g. Output->BuildIndex("entryInFile")).
        TTree photonTree(
            "Photons",
            "McMule photons (one entry per photon)"
        );

        photonTree.Branch("entryInFile", &entryInFile);
        photonTree.Branch("weight", &weight);
        photonTree.Branch("mcmuleSeed", &mcmuleSeed);
        photonTree.Branch("mcmuleEventNumber", &mcmuleEventNumber);
        photonTree.Branch("sample", &sampleId);
        photonTree.Branch("photonEnergy", &photonEnergy);
        photonTree.Branch("photonTheta", &photonTheta);
        photonTree.Branch("photonPhi", &photonPhi);
        photonTree.Branch("photonAngleToBeam", &photonAngleToBeam);
        photonTree.Branch("photonAngleToMuon", &photonAngleToMuon);
        photonTree.Branch("photonECAL2X", &photonECAL2X);
        photonTree.Branch("photonECAL2Y", &photonECAL2Y);
        photonTree.Branch("photonECAL2XRel", &photonECAL2XRel);
        photonTree.Branch("photonECAL2YRel", &photonECAL2YRel);
        photonTree.Branch("photonHitsECAL2", &photonHitsECAL2);
        photonTree.Branch("photonInECAL2Hole", &photonInECAL2Hole);
        photonTree.Branch("muonTheta", &muonTheta);
        photonTree.Branch("Q2mu", &Q2mu);
        photonTree.Branch("Q2p", &Q2p);
        photonTree.Branch("protonKineticEnergy", &protonKineticEnergy);
        photonTree.Branch("energyBalance", &energyBalance);


        // Negative-weight events (CU): own file, same tree layout.
        // CloneTree(0) copies the branch structure and binds the clones to
        // the SAME variables, so one set of variables fills either file.
        std::unique_ptr<TFile> negOutfile;
        TTree *negTree = nullptr;
        TTree *negPhotonTree = nullptr;

        if (splitNegative) {
            negOutfile.reset(TFile::Open(negativeFile.c_str(), "RECREATE"));
            if (!negOutfile || negOutfile->IsZombie()) {
                std::cerr << "Could not create ROOT file " << negativeFile << "\n";
                return 1;
            }
            negOutfile->cd();
            negTree = tree.CloneTree(0);
            negTree->SetTitle("McMule events with negative weight (subtract in the analysis)");
            negPhotonTree = photonTree.CloneTree(0);
            negPhotonTree->SetTitle("McMule photons of negative-weight events");
        }


        // Photon quantities for one photon four-vector
        auto fillPhoton = [&](const TLorentzVector &g,
                              const TLorentzVector &k,
                              const TLorentzVector &kp,
                              bool haveMuon) {

            photonEnergy = g.E();
            photonTheta = 1000.0 * g.Theta();
            photonPhi = g.Phi();
            photonAngleToBeam = 1000.0 * g.Angle(k.Vect());
            photonAngleToMuon =
                haveMuon ? 1000.0 * g.Angle(kp.Vect()) : NO_VALUE;

            if (g.Pz() > 0.0) {
                const double dz = ecal2Z - vertexZ;
                photonECAL2X = vertexX + g.Px() / g.Pz() * dz;
                photonECAL2Y = vertexY + g.Py() / g.Pz() * dz;
                photonECAL2XRel = photonECAL2X - ecal2X;
                photonECAL2YRel = photonECAL2Y - ecal2Y;
                const bool inOuter =
                    std::abs(photonECAL2XRel) < ecal2HalfX &&
                    std::abs(photonECAL2YRel) < ecal2HalfY;
                const bool inHole =
                    photonECAL2XRel > ecal2HoleXMin &&
                    photonECAL2XRel < ecal2HoleXMax &&
                    std::abs(photonECAL2YRel) < ecal2HoleHalfY;
                photonInECAL2Hole = inHole ? 1 : 0;
                photonHitsECAL2 = (inOuter && !inHole) ? 1 : 0;
            } else {
                photonECAL2X = photonECAL2Y = NO_VALUE;
                photonECAL2XRel = photonECAL2YRel = NO_VALUE;
                photonHitsECAL2 = photonInECAL2Hole = 0;
            }
        };


        // ==================================================
        // Event loop
        // ==================================================

        long long acceptedEvents = 0;
        long long acceptedNegativeEvents = 0;
        bool isNegative = false;

        double minLabBeamEnergy = 1e300;
        double maxLabBeamEnergy = -1e300;


        while (readEvent(
            lhe,
            generatorWeight,
            mcmuleEventNumber,
            beamPID,
            beamEnergy,
            beamMomentumX,
            beamMomentumY,
            beamMomentumZ,
            scatteredPID,
            scatteredEnergy,
            scatteredMomentumX,
            scatteredMomentumY,
            scatteredMomentumZ
        )) {


            // ------------------------------------------------
            // Weighted mode: keep every event with its weight
            // ------------------------------------------------

            isNegative = false;

            if (weightedMode) {
                weight = generatorWeight;
            } else {

            // ------------------------------------------------
            // Negative NLO events: dropped (old) or own file
            // ------------------------------------------------

            isNegative = generatorWeight < 0.0;

            if (isNegative && !splitNegative)
                continue;


            // ------------------------------------------------
            // Accept/reject unweighting (same rule for both signs)
            // ------------------------------------------------

            double probability =
                std::abs(generatorWeight) / maxWeight;

            // Numerical safety
            if (probability > 1.0)
                probability = 1.0;


            const double randomNumber =
                uniform(rng);


            if (randomNumber >= probability)
                continue;


            // Output event is unweighted; sign kept for the subtraction
            weight = isNegative ? -1.0 : 1.0;

            }  // end unweighted mode


            // ==================================================
            // CMS -> LAB
            //
            // IMPORTANT:
            // CMS moving in +z relative to lab.
            // Therefore CMS -> lab uses +beta.
            //
            // beta is computed PER EVENT (needed with beam energy
            // spread, where s changes from event to event): in the
            // CMS the target proton moves with -p*, so the lab
            // (proton rest frame) moves with beta = |p*| / E_p*.
            // For a fixed 100 GeV beam this equals the old constant
            // beta = p_beam / (E_beam + m_p).
            // ==================================================

            const double pStar = std::sqrt(
                beamMomentumX * beamMomentumX
                + beamMomentumY * beamMomentumY
                + beamMomentumZ * beamMomentumZ
            );
            const double betaEvent =
                pStar / std::sqrt(pStar * pStar + mp * mp);

            TLorentzVector beam;

            beam.SetPxPyPzE(
                beamMomentumX,
                beamMomentumY,
                beamMomentumZ,
                beamEnergy
            );


            beam.Boost(
                0.0,
                0.0,
                +betaEvent
            );


            beamMomentumX = beam.Px();
            beamMomentumY = beam.Py();
            beamMomentumZ = beam.Pz();
            beamEnergy     = beam.E();

            minLabBeamEnergy = std::min(minLabBeamEnergy, beamEnergy);
            maxLabBeamEnergy = std::max(maxLabBeamEnergy, beamEnergy);


            // ------------------------------------------------
            // Boost final-state particles
            // ------------------------------------------------

            for (size_t i = 0;
                 i < scatteredPID.size();
                 ++i) {

                TLorentzVector p;

                p.SetPxPyPzE(
                    scatteredMomentumX[i],
                    scatteredMomentumY[i],
                    scatteredMomentumZ[i],
                    scatteredEnergy[i]
                );


                p.Boost(
                    0.0,
                    0.0,
                    +betaEvent
                );


                scatteredMomentumX[i] =
                    p.Px();

                scatteredMomentumY[i] =
                    p.Py();

                scatteredMomentumZ[i] =
                    p.Pz();

                scatteredEnergy[i] =
                    p.E();
            }


            // ------------------------------------------------
            // Derived observables (lab frame)
            // ------------------------------------------------

            entryInFile = isNegative ? acceptedNegativeEvents : acceptedEvents;

            nPhotons = 0;
            hasPhoton = 0;
            photonEnergy = photonTheta = photonPhi = NO_VALUE;
            photonAngleToBeam = photonAngleToMuon = NO_VALUE;
            photonECAL2X = photonECAL2Y = NO_VALUE;
            photonECAL2XRel = photonECAL2YRel = NO_VALUE;
            photonHitsECAL2 = photonInECAL2Hole = 0;
            muonTheta = Q2mu = Q2p = NO_VALUE;
            protonKineticEnergy = protonTheta = energyBalance = NO_VALUE;

            const TLorentzVector k(
                beamMomentumX, beamMomentumY, beamMomentumZ, beamEnergy
            );
            const TLorentzVector P(0.0, 0.0, 0.0, mp);  // proton at rest in lab

            TLorentzVector kp, Pp;
            bool haveMuon = false;
            bool haveProton = false;
            std::vector<TLorentzVector> photons;

            for (size_t i = 0; i < scatteredPID.size(); ++i) {

                const TLorentzVector v(
                    scatteredMomentumX[i],
                    scatteredMomentumY[i],
                    scatteredMomentumZ[i],
                    scatteredEnergy[i]
                );

                if (std::abs(scatteredPID[i]) == 13 && !haveMuon) {
                    kp = v;
                    haveMuon = true;
                } else if (scatteredPID[i] == 2212 && !haveProton) {
                    Pp = v;
                    haveProton = true;
                } else if (scatteredPID[i] == 22) {
                    photons.push_back(v);
                }
            }

            if (haveMuon) {
                muonTheta = 1000.0 * kp.Theta();
                Q2mu = -(k - kp).M2();
            }

            if (haveProton) {
                Q2p = -(P - Pp).M2();
                protonKineticEnergy = Pp.E() - mp;
                protonTheta = 1000.0 * Pp.Theta();
            }

            if (haveMuon && haveProton) {
                energyBalance = k.E() - kp.E() - protonKineticEnergy;
            }

            nPhotons = static_cast<int>(photons.size());
            hasPhoton = nPhotons > 0 ? 1 : 0;

            // One Photons-tree entry per photon, and the vectors in "Output"
            allPhotonEnergy.clear(); allPhotonTheta.clear(); allPhotonPhi.clear();
            allPhotonAngleToBeam.clear(); allPhotonAngleToMuon.clear();
            allPhotonECAL2X.clear(); allPhotonECAL2Y.clear();
            allPhotonHitsECAL2.clear(); allPhotonInECAL2Hole.clear();
            for (const auto &g : photons) {
                fillPhoton(g, k, kp, haveMuon);
                if (isNegative) negPhotonTree->Fill();
                else photonTree.Fill();
                allPhotonEnergy.push_back(photonEnergy);
                allPhotonTheta.push_back(photonTheta);
                allPhotonPhi.push_back(photonPhi);
                allPhotonAngleToBeam.push_back(photonAngleToBeam);
                allPhotonAngleToMuon.push_back(photonAngleToMuon);
                allPhotonECAL2X.push_back(photonECAL2X);
                allPhotonECAL2Y.push_back(photonECAL2Y);
                allPhotonHitsECAL2.push_back(photonHitsECAL2);
                allPhotonInECAL2Hole.push_back(photonInECAL2Hole);
            }

            // Output tree keeps the hardest photon
            if (hasPhoton) {
                const auto hardest = std::max_element(
                    photons.begin(), photons.end(),
                    [](const TLorentzVector &a, const TLorentzVector &b) {
                        return a.E() < b.E();
                    }
                );
                fillPhoton(*hardest, k, kp, haveMuon);
            }


            if (isNegative) {
                ++acceptedNegativeEvents;
                negTree->Fill();
            } else {
                ++acceptedEvents;
                tree.Fill();
            }
        }


        // ==================================================
        // Write ROOT file
        // ==================================================

        // ==================================================
        // RunInfo: one entry with everything needed to normalize this file
        // and to know where it came from. sigma of any selection of events:
        //   sigma_sel [ub] = sum(weight over selected events) * eventWeightToMicrobarn
        // (unweighted: weight = +-1, factor = max|w| / N_total * conv;
        //  weighted:   weight = McMule weight, factor = conv / N_total).
        // Several files of the same sample: average their sigmas weighted by
        // nTotal, i.e. use sum(sumW) / sum(nTotal) * conv.
        // ==================================================

        const double eventWeightToMicrobarn = totalEvents > 0
            ? (weightedMode ? CONV_UB : maxWeight * CONV_UB) / totalEvents
            : 0.0;

        auto writeRunInfo = [&](TFile &f, bool negativeFile) {
            f.cd();
            TTree info("RunInfo", "normalization and provenance of this file (one entry)");
            std::string sInput = inputFile, sMode = weightedMode ? "weighted" : (splitNegative ? "unweighted, negative events split off" : "unweighted, negative events dropped");
            std::string sLabel = sampleLabel, sPieces = header.pieces, sFlavour = header.flavour;
            std::string sParams = header.parameters, sGitrev = header.gitrev;
            std::string sContent = negativeFile ? "negative-weight events only (weight = -1)" : (weightedMode ? "all events" : "positive-weight events (weight = +1)");
            std::string sConverter = "lhe_to_root.cpp 2026-12-19";
            int seedOut = mcmuleSeed, sampleOut = sampleId;
            long long nTot = totalEvents, nNeg = negativeEvents, nAcc = acceptedEvents, nAccNeg = acceptedNegativeEvents;
            unsigned long long rngSeed = seed;
            double xiOut = xiCut, epsOut = photonCutMeV, sOut = header.s, ebeam = Ebeam;
            double xsec = header.xsecup, xerr = header.xerrup, xmax = header.xmaxup;
            double sw = sumW, saw = sumAbsW, sw2 = sumW2, mw = maxWeight, conv = CONV_UB;
            double sig = sigmaUb, sigErr = sigmaErrUb, perEvent = eventWeightToMicrobarn;
            info.Branch("inputFile", &sInput);
            info.Branch("content", &sContent);
            info.Branch("mode", &sMode);
            info.Branch("sample", &sampleOut);
            info.Branch("sampleLabel", &sLabel);
            info.Branch("mcmuleSeed", &seedOut);
            info.Branch("xiCut", &xiOut);
            info.Branch("photonCutMeV", &epsOut);
            info.Branch("nominalBeamEnergyGeV", &ebeam);
            info.Branch("pieces", &sPieces);
            info.Branch("flavour", &sFlavour);
            info.Branch("mcmuleParameters", &sParams);
            info.Branch("mcmuleGitrev", &sGitrev);
            info.Branch("sMeV2", &sOut);
            info.Branch("lheXSECUP", &xsec);
            info.Branch("lheXERRUP", &xerr);
            info.Branch("lheXMAXUP", &xmax);
            info.Branch("nTotal", &nTot);
            info.Branch("nNegative", &nNeg);
            info.Branch("sumW", &sw);
            info.Branch("sumAbsW", &saw);
            info.Branch("sumW2", &sw2);
            info.Branch("maxAbsW", &mw);
            info.Branch("convMeV2ToMicrobarn", &conv);
            info.Branch("sigmaMicrobarn", &sig);
            info.Branch("sigmaErrMicrobarn", &sigErr);
            info.Branch("eventWeightToMicrobarn", &perEvent);
            info.Branch("nWrittenPositive", &nAcc);
            info.Branch("nWrittenNegative", &nAccNeg);
            info.Branch("unweightingSeed", &rngSeed);
            info.Branch("converter", &sConverter);
            info.Fill();
            info.Write();
        };

        outfile.cd();

        tree.Write();

        photonTree.Write();

        writeRunInfo(outfile, false);

        outfile.Close();

        if (splitNegative) {
            negOutfile->cd();
            negTree->Write();
            negPhotonTree->Write();
            writeRunInfo(*negOutfile, true);
            negOutfile->Close();
        }

        std::cout
            << "Events written: " << acceptedEvents
            << (splitNegative ? ", negative events written: "
                                + std::to_string(acceptedNegativeEvents) : std::string())
            << "\n";


        // ==================================================
        // Log
        // ==================================================

        logFile
            << "Finished.\n"
            << "Mode: "
            << (weightedMode ? "weighted" : "unweighted") << "\n"
            << "Random seed: "
            << seed << "\n"
            << "CMS -> lab beta (nominal 100 GeV; boost is computed per event): "
            << beta << "\n"
            << "Lab beam energy range of written events: "
            << minLabBeamEnergy << " - " << maxLabBeamEnergy << " GeV\n"
            << "Total events processed: "
            << totalEvents << "\n"
            << "Negative events: "
            << negativeEvents << "\n"
            << "Maximum |weight|: "
            << maxWeight << "\n"
            << "McMule seed: " << mcmuleSeed << ", xi_c: " << xiCut
            << ", photon cut [MeV]: " << photonCutMeV << ", sample: " << sampleId << " (" << sampleLabel << ")\n"
            << "Cross section of this file: " << sigmaUb << " +- " << sigmaErrUb << " ub\n"
            << "Event weight -> ub: " << eventWeightToMicrobarn << "\n"
            << (weightedMode ? "Weighted events written: "
                             : "Unweighted events written: ")
            << acceptedEvents << "\n";

        if (splitNegative) {
            logFile
                << "Negative-weight events written (weight = -1): "
                << acceptedNegativeEvents << " -> " << negativeFile << "\n";
        }


        if (totalEvents > 0) {

            logFile
                << "Acceptance fraction: "
                << static_cast<double>(acceptedEvents)
                   / static_cast<double>(totalEvents)
                << "\n";
        }


        return 0;
    }

    catch (const std::exception &e) {

        std::cerr
            << "ERROR: "
            << e.what()
            << "\n";

        return 1;
    }
}