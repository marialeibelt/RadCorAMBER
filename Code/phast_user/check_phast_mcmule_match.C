// Validate the extended u300 PRM tree and test PHAST <-> McMule matching.
// Usage: root -l -b -q 'check_phast_mcmule_match.C+("PHAST.root","McMule_batch.root")'
// Needs the extended u300 tree. Matches every PHAST event to its McMule entry
// by the primary-muon 3-momentum and reports residuals.
#include <TFile.h>
#include <TTree.h>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <set>
#include <map>

struct Stat {
    double n = 0, s = 0, s2 = 0, mn = 1e300, mx = -1e300;
    void add(double v) { n++; s += v; s2 += v * v; mn = std::min(mn, v); mx = std::max(mx, v); }
    void print(const char* name) const {
        if (n == 0) { printf("  %-40s (no entries)\n", name); return; }
        const double m = s / n;
        printf("  %-40s n=%6.0f mean=% .4e rms=%.4e min=% .4e max=% .4e\n", name, n, m,
               std::sqrt(std::max(0.0, s2 / n - m * m)), mn, mx);
    }
};

void check_phast_mcmule_match(const char* phastFile, const char* mcmuleFile)
{
    // ---------------- McMule table ----------------
    TFile fm(mcmuleFile);
    TTree* tm = (TTree*)fm.Get("Output");
    double beamE, vX, vY, vZ, bpx, bpy, bpz, weight;
    std::vector<int>* sPID = nullptr;
    std::vector<double>*sE = nullptr, *sX = nullptr, *sY = nullptr, *sZ = nullptr;
    tm->SetBranchAddress("beamEnergy", &beamE);
    tm->SetBranchAddress("beamMomentumX", &bpx);
    tm->SetBranchAddress("beamMomentumY", &bpy);
    tm->SetBranchAddress("beamMomentumZ", &bpz);
    tm->SetBranchAddress("vertexX", &vX);
    tm->SetBranchAddress("vertexY", &vY);
    tm->SetBranchAddress("vertexZ", &vZ);
    tm->SetBranchAddress("weight", &weight);
    tm->SetBranchAddress("scatteredPID", &sPID);
    tm->SetBranchAddress("scatteredEnergy", &sE);
    tm->SetBranchAddress("scatteredMomentumX", &sX);
    tm->SetBranchAddress("scatteredMomentumY", &sY);
    tm->SetBranchAddress("scatteredMomentumZ", &sZ);

    struct MM { double mu[4]; double beamE, vz; std::vector<int> pid; std::vector<double> E, x, y, z; };
    std::vector<MM> mm;
    for (Long64_t i = 0; i < tm->GetEntries(); ++i) {
        tm->GetEntry(i);
        MM r;
        r.beamE = beamE; r.vz = vZ;
        r.pid = *sPID; r.E = *sE; r.x = *sX; r.y = *sY; r.z = *sZ;
        for (size_t k = 0; k < sPID->size(); ++k)
            if (std::abs((*sPID)[k]) == 13) { r.mu[0] = (*sX)[k]; r.mu[1] = (*sY)[k]; r.mu[2] = (*sZ)[k]; r.mu[3] = (*sE)[k]; }
        mm.push_back(r);
    }
    printf("McMule entries: %zu\n", mm.size());

    // ---------------- PHAST tree ----------------
    TFile fp(phastFile);
    TTree* t = (TTree*)fp.Get("UserEvent300/PRM");
    printf("PHAST entries: %lld, branches: %d\n", t->GetEntries(), t->GetListOfBranches()->GetEntries());

    int run, spill, evs, mcev, isMC, nTr, nV, nPrim, iBeam, iMu, iVtx, clN, ibv, hasMuMC, hasMuReco, ifi;
    Long64_t eif, uen;
    double bE, bpzP, pvz, sumE, sumPx, sumPy, sumPz, beamRecoE, Emu_reco;
    std::string* infile = nullptr, *tag = nullptr;
    std::vector<int>* pdg = nullptr, *prim = nullptr, *isb = nullptr, *clEcal = nullptr, *clCh = nullptr, *mcClus = nullptr, *mcRT = nullptr, *outQ = nullptr, *trkQ = nullptr;
    std::vector<double>* E = nullptr, *px = nullptr, *py = nullptr, *pz = nullptr;
    std::vector<float>* clE = nullptr, *clT = nullptr, *mcDr = nullptr;
    t->SetBranchAddress("run", &run);
    t->SetBranchAddress("spill", &spill);
    t->SetBranchAddress("ev_in_spill", &evs);
    t->SetBranchAddress("mc_event_number", &mcev);
    t->SetBranchAddress("unique_ev_num", &uen);
    t->SetBranchAddress("is_mc", &isMC);
    t->SetBranchAddress("event_in_file", &eif);
    t->SetBranchAddress("input_file_index", &ifi);
    t->SetBranchAddress("input_file", &infile);
    t->SetBranchAddress("sample_tag", &tag);
    t->SetBranchAddress("mc_n_track", &nTr);
    t->SetBranchAddress("mc_n_vertex", &nV);
    t->SetBranchAddress("mc_n_primary", &nPrim);
    t->SetBranchAddress("mc_i_beam", &iBeam);
    t->SetBranchAddress("mc_i_muon", &iMu);
    t->SetBranchAddress("mc_i_intvtx", &iVtx);
    t->SetBranchAddress("mc_beam_E", &bE);
    t->SetBranchAddress("mc_beam_pz", &bpzP);
    t->SetBranchAddress("mc_primvtx_z", &pvz);
    t->SetBranchAddress("mc_sumout_E", &sumE);
    t->SetBranchAddress("mc_sumout_px", &sumPx);
    t->SetBranchAddress("mc_sumout_py", &sumPy);
    t->SetBranchAddress("mc_sumout_pz", &sumPz);
    t->SetBranchAddress("mc_pdg", &pdg);
    t->SetBranchAddress("mc_is_primary", &prim);
    t->SetBranchAddress("mc_is_beam", &isb);
    t->SetBranchAddress("mc_E", &E);
    t->SetBranchAddress("mc_px", &px);
    t->SetBranchAddress("mc_py", &py);
    t->SetBranchAddress("mc_pz", &pz);
    t->SetBranchAddress("mc_reco_track", &mcRT);
    t->SetBranchAddress("mc_clus", &mcClus);
    t->SetBranchAddress("mc_clus_dr", &mcDr);
    t->SetBranchAddress("cl_n", &clN);
    t->SetBranchAddress("cl_E", &clE);
    t->SetBranchAddress("cl_t", &clT);
    t->SetBranchAddress("cl_ecal", &clEcal);
    t->SetBranchAddress("cl_charged", &clCh);
    t->SetBranchAddress("i_best_vertex", &ibv);
    t->SetBranchAddress("out_q", &outQ);
    t->SetBranchAddress("trk_q", &trkQ);
    t->SetBranchAddress("beam_reco_E", &beamRecoE);
    t->SetBranchAddress("E_mu_reco", &Emu_reco);
    t->SetBranchAddress("has_muon_TGEANT_MC", &hasMuMC);
    t->SetBranchAddress("has_muon_reco", &hasMuReco);

    Stat sNtr, sNv, sNprim, sClN, sClE[3], sClT, sOut, sTrk, sBE, sBRE;
    Stat dpBest, dp2nd, dEmu, dpP, dpG, dEsum, dPsum, dEbeam, dVz, dEbeamTG, gDr;
    std::map<int, int> nClEcal;
    int nMuFound = 0, nLegacyMu = 0, nMatched = 0, nGammaPrim = 0, nGammaWithClus = 0, nVtx = 0;
    int nAmbig = 0;
    std::set<std::string> files, tags;
    std::map<long, int> offEif, offMcev;
    std::set<int> usedMM;
    std::vector<int> nPdg(5, 0);
    const double Mp = 0.938272088;  // PDG 2022 proton mass [GeV]

    for (Long64_t j = 0; j < t->GetEntries(); ++j) {
        t->GetEntry(j);
        if (j < 3 || j == t->GetEntries() - 1)
            printf("  entry %lld: run=%d spill=%d ev_in_spill=%d mc_event_number=%d unique=%lld event_in_file=%lld file_index=%d\n",
                   j, run, spill, evs, mcev, uen, eif, ifi);
        files.insert(*infile); tags.insert(*tag);
        sNtr.add(nTr); sNv.add(nV); sNprim.add(nPrim); sClN.add(clN);
        sOut.add(outQ->size()); sTrk.add(trkQ->size());
        if (ibv >= 0) nVtx++;
        if (hasMuMC) nLegacyMu++;
        if (bE > -9000) sBE.add(bE);
        if (beamRecoE > -9000) sBRE.add(beamRecoE);
        for (int c = 0; c < clN; ++c) {
            nClEcal[(*clEcal)[c]]++;
            const int ec = (*clEcal)[c];
            if (ec >= 0 && ec <= 2) sClE[ec].add((*clE)[c]);
            if ((*clT)[c] > -9000) sClT.add((*clT)[c]);
        }
        for (int i = 0; i < nTr; ++i) {
            if (!(*prim)[i]) continue;
            if ((*pdg)[i] == 22) {
                nGammaPrim++;
                if ((*mcClus)[i] >= 0) { nGammaWithClus++; gDr.add((*mcDr)[i]); }
            }
        }
        if (iMu < 0) continue;
        nMuFound++;

        // nearest McMule entry by muon 3-momentum
        double best = 1e300, second = 1e300; int ib = -1;
        for (size_t k = 0; k < mm.size(); ++k) {
            const double d = std::sqrt(std::pow((*px)[iMu] - mm[k].mu[0], 2) + std::pow((*py)[iMu] - mm[k].mu[1], 2) +
                                       std::pow((*pz)[iMu] - mm[k].mu[2], 2));
            if (d < best) { second = best; best = d; ib = int(k); }
            else if (d < second) second = d;
        }
        dpBest.add(best); dp2nd.add(second);
        if (second < 1e-3) nAmbig++;
        if (best > 1e-4) continue;
        nMatched++;
        if (usedMM.count(ib)) printf("  WARNING: McMule entry %d matched twice\n", ib);
        usedMM.insert(ib);
        offEif[ib - long(eif)]++;
        offMcev[ib - long(mcev)]++;
        const MM& r = mm[ib];
        dEmu.add((*E)[iMu] - r.mu[3]);
        // proton / photon
        for (size_t k = 0; k < r.pid.size(); ++k) {
            if (r.pid[k] != 2212 && r.pid[k] != 22) continue;
            double bd = 1e300;
            for (int i = 0; i < nTr; ++i) {
                if (!(*prim)[i] || (*pdg)[i] != r.pid[k]) continue;
                bd = std::min(bd, std::sqrt(std::pow((*px)[i] - r.x[k], 2) + std::pow((*py)[i] - r.y[k], 2) + std::pow((*pz)[i] - r.z[k], 2)));
            }
            if (bd < 1e299) (r.pid[k] == 2212 ? dpP : dpG).add(bd);
        }
        dEsum.add(sumE - Mp - r.beamE);
        dPsum.add(std::sqrt(sumPx * sumPx + sumPy * sumPy) - 0.0);
        dEbeam.add(bE - r.beamE);
        dVz.add(pvz * 10.0 - r.vz);
        int np = 0; for (int i = 0; i < nTr; ++i) if ((*prim)[i]) np++;
        if (np == int(r.pid.size())) nPdg[0]++; else nPdg[1]++;
    }

    printf("\n--- identity ---\n  files:"); for (auto& f : files) printf(" %s", f.c_str());
    printf("\n  sample_tag:"); for (auto& s : tags) printf(" '%s'", s.c_str());
    printf("\n--- sizes ---\n");
    sNtr.print("mc_n_track"); sNv.print("mc_n_vertex"); sNprim.print("mc_n_primary");
    sClN.print("cl_n"); sOut.print("n out particles (best vtx)"); sTrk.print("n reco tracks");
    printf("  clusters per cl_ecal id:"); for (auto& p : nClEcal) printf("  [%d]=%d", p.first, p.second); printf("\n");
    sClE[1].print("cl_E ECAL1 [GeV]"); sClE[2].print("cl_E ECAL2 [GeV]"); sClT.print("cl_t (with time) [ns]");
    sBE.print("mc_beam_E [GeV]"); sBRE.print("beam_reco_E [GeV]");
    printf("  events with best primary vertex: %d\n", nVtx);
    printf("\n--- MC interaction ---\n  new search finds MC muon in %d events; legacy has_muon_TGEANT_MC==1 in %d\n", nMuFound, nLegacyMu);
    printf("  primary MC photons: %d, with an ECAL cluster assigned: %d\n", nGammaPrim, nGammaWithClus);
    gDr.print("mc_clus_dr of primary photons [cm]");
    printf("\n--- PHAST <-> McMule matching (muon 3-momentum) ---\n");
    dpBest.print("|dp| best match [GeV]"); dp2nd.print("|dp| second best [GeV]");
    printf("  ambiguous (2nd best < 1 MeV): %d\n", nAmbig);
    printf("  matched (|dp|<1e-4 GeV): %d, distinct McMule entries used: %zu of %zu\n", nMatched, usedMM.size(), mm.size());
    printf("  offset (McMule entry - event_in_file):"); for (auto& p : offEif) printf(" %ld:%d", p.first, p.second); printf("\n");
    printf("  offset (McMule entry - mc_event_number):"); for (auto& p : offMcev) printf(" %ld:%d", p.first, p.second); printf("\n");
    printf("  primary multiplicity equals McMule multiplicity: %d, differs: %d\n", nPdg[0], nPdg[1]);
    dEmu.print("E_mu(PHAST) - E_mu(McMule) [GeV]");
    dpP.print("|dp| proton [GeV]"); dpG.print("|dp| photon [GeV]");
    dEsum.print("mc_sumout_E - M_p - E_beam(McMule) [GeV]");
    dPsum.print("pT of mc_sumout [GeV]");
    dEbeam.print("mc_beam_E - E_beam(McMule) [GeV]");
    dVz.print("mc_primvtx_z[mm] - vertexZ(McMule) [mm]");
}
