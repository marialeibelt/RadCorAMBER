#include <iostream>
#include <cmath>
#include <algorithm>
#include <string>
#include <vector>
#include <sstream>
#include <cctype>

#include "TH1.h"
#include "TH2.h"
#include "TTree.h"
#include "TFile.h"
#include "TNamed.h"
#include "TDirectory.h"
#include "TLorentzVector.h"
#include "TVector3.h"

#include "Phast.h"
#include "PaEvent.h"
#include "PaAlgo.h"
#include "PaTrack.h"
#include "PaMCtrack.h"
#include "PaSetup.h"
#include "G3part.h"

// ============================================================================
// AMBER PRM mu-p analysis
//
// PHAST UserEvent300
//
// Terminology used here:
//   TGEANT_MC = MC truth transported/stored by AMBER TGEANT and kept in mDST
//   RECO      = CORAL reconstruction
//
// The same routine can be run on LO and NLO samples.
// Photon variables remain at their default values for events without a
// primary radiative photon.
//
// Final analysis window used below:
//   0.316 < theta_mu^LAB < 2.0 mrad
//
// IMPORTANT:
//   theta_*_z    = polar angle with respect to the nominal +z beam axis.
//                  This matches the LAB-angle convention used in the McMule
//                  / eventgen analysis via TLorentzVector::Theta().
//   theta_*_beam = angle relative to the actual incoming beam direction.
// ============================================================================
//
// ============================================================================
// EXTENDED CONTENT (2026-12-19): "keep everything" branches
// ============================================================================
// All branches listed above/below "event_index" ... "gamma_conversion_z_cm"
// are unchanged. The branches below were ADDED so that every later
// distribution can be made from this tree once the mDST has been deleted.
//
// Units (PHAST conventions):
//   energy / momentum : GeV, GeV/c
//   positions         : cm   (PHAST converts CORAL/TGEANT mm -> cm)
//   times             : ns
//   angles            : rad unless the branch name ends in _mrad
//   Invalid value     : -9999 for floating-point quantities, -1 for indices
//
// Index conventions: all *_index / *_track / *_clus / *_vtx / *_mother
// branches are 0-based positions in the vector branches of the SAME entry
// (e.g. mc_mother[i] is an index into the mc_* vectors). -1 = none.
//
// --- event identity --------------------------------------------------------
//   spill, ev_in_spill, trig_mask        int    PaEvent header words 2,3,1
//   unique_ev_num                        long64 PaEvent::UniqueEvNum()
//   is_mc                                int    PaEvent::IsMC()
//   mc_event_number                      int    = EvInSpill() for MC. For
//        TGEANT input CORAL sets it to CsGeant3::getEventNb(), i.e. the
//        sequential number (1-based) of the event in the .tgeant file (CORAL
//        counter, NOT the McMule tree entry: TGEANT may skip McMule entries
//        whose beam misses the target and wraps around at the end of the
//        McMule tree, see TGEANT T4ROOTFileBeam.cc / T4ROOTFileEvent.cc).
//        -1 for real data.
//        NOTE: run (= CsTGEANT RunNumber option) and spill are identical for
//        ALL MC files of a production, so the file identity must come from
//        input_file.
//   input_file        std::string  basename of the mDST being read
//   input_file_index  int          PHAST input-file counter (Phast::ifile)
//   event_in_file     long64       0-based entry counter inside input_file
//   sample_tag        std::string  first PHAST "-T <text>" option, "" if none
//        (lets the job script label LO/NLO/CU/... samples without recompiling)
//
// --- full MC truth (momenta/energies in double precision as stored in the
//     mDST; vertex positions and times in float) ---------------------------
//   mc_n_track, mc_n_vertex              int
//   mc_g3pid  vector<int>    GEANT3 particle id (PaMCtrack::Pid())
//   mc_pdg    vector<int>    PDG code converted from GEANT3 id (0 = unknown)
//   mc_q      vector<int>    charge [e]
//   mc_E, mc_px, mc_py, mc_pz  vector<double>  [GeV] RAW mDST values.
//        WARNING: the MC beam track is stored with reversed 3-momentum
//        (pz < 0, beam tracked backwards from the vertex). Use mc_beam_* for
//        the physical beam vector.
//   mc_vtx     vector<int>    index of the vertex of origin (mcv_*)
//   mc_mother  vector<int>    index of the mother track (-1 for beam/pileup)
//   mc_vx, mc_vy, mc_vz  vector<float>   origin-vertex position [cm]
//   mc_is_beam    vector<int>  1 = MC beam track
//   mc_is_primary vector<int>  1 = produced in the beam interaction vertex
//        (mc_i_intvtx) and not the beam itself, i.e. the McMule final-state
//        particles injected by TGEANT (mu', p, gamma). Delta rays /
//        bremsstrahlung of the beam upstream of the interaction are NOT
//        primary. For TGEANT input the interaction vertex is MC vertex 0
//        (no incoming track; the beam is attached to it as an outgoing
//        track, see CORAL CsGeant3::readTgeantKine).
//   mc_is_pileup  vector<int>  PaMCtrack::IsPileup()
//   mc_n_mchits   vector<int>  number of MC hits
//   mc_reco_track vector<int>  associated reconstructed track (trk_* index)
//   mc_clus, mc_clus_dr  vector<int>/vector<float>  for MC photons (g3pid 1)
//        only: nearest ECAL cluster (cl_* index, any charge) after straight
//        extrapolation from the origin vertex to the cluster z, and the
//        transverse distance [cm]; -1 / -9999 otherwise.
//   mcv_x, mcv_y, mcv_z [cm], mcv_t [ns]  vector<float>   MC vertex table
//   mcv_in_track   vector<int>  incoming MC track (-1 = none)
//   mcv_is_primary vector<int>  PaMCvertex::IsPrimary()
//   mcv_n_out      vector<int>  number of outgoing MC tracks
//   mc_i_beam, mc_i_muon, mc_i_intvtx   int  indices of the MC beam, the
//        primary scattered muon and the beam interaction vertex
//   mc_n_primary   int     number of mc_is_primary tracks
//   mc_beam_E, mc_beam_px, mc_beam_py, mc_beam_pz  double [GeV]  MC beam
//        four-vector with PHYSICAL direction (+z). CORAL stores the TGEANT
//        beam AT THE INTERACTION POINT (TGEANT beamData particle 0, i.e.
//        after energy loss in the material upstream; momentum reversed in the
//        mDST). TGEANT injects the McMule final state unchanged, so this is
//        in general NOT the McMule beam (differences of O(10 MeV) seen);
//        use mc_sumout_* for the McMule beam.
//   mc_beam_flipped int  1 if the raw beam 3-vector had pz < 0 and was flipped
//   mc_primvtx_x/y/z [cm], mc_primvtx_t [ns]  double  beam interaction vertex
//   mc_sumout_E, mc_sumout_px, mc_sumout_py, mc_sumout_pz  double [GeV]
//        sum of the four-vectors of all mc_is_primary tracks
//        = p_beam + p_target of the McMule event (four-momentum
//        conservation); mc_sumout_E - M_p is the McMule beam energy.
//   E_beam_mcmule_MC   double [GeV]  McMule beam energy = mc_sumout_E - M_p,
//        with M_p = sqrt(E^2 - p^2) of the primary MC proton (CORAL/Geant3
//        uses M_p = 0.93827231 GeV, McMule 0.938272088 GeV; using the track's
//        own mass keeps lepton and hadron Q2 consistent to ~1e-11 relative).
//   Q2_mcmule_lep_MC   double [GeV^2]  -(k - k')^2 with the McMule beam k
//        (from mc_sumout_*) and the primary MC muon k'. This is the true
//        leptonic Q2 of the generated event. Q2_TGEANT_MC (legacy) instead
//        uses TGEANT's beam at the vertex. McMule generates the beam exactly
//        along +z; TGEANT starts it upstream and at the vertex its direction
//        differs from +z by 37 urad (median; 90 % quantile 73 urad), while
//        the McMule final state is passed on unrotated. Since the muon
//        scattering angle is of the same size (median 45 urad), the legacy
//        Q2 is far off at small Q2 (median +49 %, tested 2026-12-19). The
//        ~5 MeV energy difference of the two beams changes Q2 by only 5e-5.
//   Q2_mcmule_had_MC   double [GeV^2]  2 M_p (E_p - M_p) of the primary MC
//        proton (hadronic Q2; equals Q2_mcmule_lep_MC without a real photon).
//
// --- calorimeter clusters (all calorimeters; float precision as stored) ---
//   cl_n  int
//   cl_E, cl_Eerr, cl_E_uncorr [GeV], cl_x, cl_y, cl_z, cl_xerr, cl_yerr [cm],
//   cl_t [ns] (-9999 if no time), cl_chi2       vector<float>
//   cl_ndf, cl_size (PaCaloClus::Size()), cl_ncells (stored cells),
//   cl_calo (index in PaSetup calorimeter list, names in TNamed
//   "calorimeter_names"), cl_ecal (0/1/2 for ECAL0/1/2, 10+n for HCALn,
//   -1 other), cl_track (associated reco track, -1 = neutral),
//   cl_charged (1 if cl_track >= 0)               vector<int>
//
// --- reconstruction ---------------------------------------------------------
//   i_best_vertex  int   index of the best primary vertex (-1 = none)
//   vtx_x, vtx_y, vtx_z [cm], vtx_chi2    vector<float>   all vertices
//   vtx_ndf, vtx_nout, vtx_is_primary, vtx_is_best, vtx_beam_track
//                                        vector<int>
//   trk_*  all reconstructed tracks (first measured helix, vTPar(0)):
//     trk_q, trk_has_mom, trk_nhits, trk_ndf, trk_is_beam, trk_mc
//     (PaTrack::iMCtrack, mc_* index), trk_particle       vector<int>
//     trk_px, trk_py, trk_pz, trk_p [GeV], trk_x, trk_y, trk_z,
//     trk_zfirst, trk_zlast [cm], trk_chi2, trk_time, trk_time_sigma [ns],
//     trk_xx0 [X0]                                          vector<float>
//   out_*  outgoing particles of the best primary vertex, momentum at vertex:
//     out_particle, out_track (trk_* index), out_q, out_mc, out_clus
//     (first associated cl_* cluster, -1 = none)          vector<int>
//     out_px, out_py, out_pz, out_p [GeV]                   vector<double>
//   beam_reco_track int, beam_reco_E/px/py/pz double [GeV] (muon mass) at
//     the best primary vertex
//   mu_reco_particle, mu_reco_track  int   scattered-muon candidate used
//     for E_mu_reco etc.; mu_reco_px/py/pz double [GeV]
// ============================================================================

namespace {

// GEANT3 particle id -> PDG code for the particles that can appear here.
int u300_G3toPDG(int g3)
{
    static const int table[50] = {
        0,                                   //  0 (unused)
        22, -11, 11, 12, -13, 13, 111, 211, -211, 130,       //  1-10
        321, -321, 2112, 2212, -2212, 310, 221, 3122, 3222, 3212,   // 11-20
        3112, 3322, 3312, 3334, -2112, -3122, -3222, -3212, -3112, -3322, // 21-30
        -3312, -3334, 0, 0, 0, 0, 0, 0, 0, 0,                         // 31-40
        0, 0, 0, 0, 1000010020, 1000010030, 1000020040, 0, 1000020030 // 41-49
    };
    if (g3 >= 0 && g3 < 50) return table[g3];
    return 0;
}

// Calorimeter name -> compact id: EC0n -> n, HC0n -> 10+n, otherwise -1.
int u300_CaloId(const std::string& name)
{
    if (name.size() >= 4 && std::isdigit((unsigned char)name[3])) {
        if (name.compare(0, 3, "EC0") == 0) return name[3] - '0';
        if (name.compare(0, 3, "HC0") == 0) return 10 + (name[3] - '0');
    }
    return -1;
}

std::string u300_BaseName(const std::string& path)
{
    const std::string::size_type pos = path.find_last_of('/');
    return (pos == std::string::npos) ? path : path.substr(pos + 1);
}

} // namespace

void UserEvent300(PaEvent& e)
{
    const double M_mu = G3partMass[5];

    // ------------------------------------------------------------------------
    // Analysis settings
    // ------------------------------------------------------------------------
    const double THETA_FINAL_MIN_MRAD = 0.316;
    const double THETA_FINAL_MAX_MRAD = 2.000;

    // Reconstructed photon candidates: neutral calorimeter clusters in ECAL2.
    const std::string CALO_PREFIX = "EC02";

    // Store/count both all neutral clusters and clusters above 200 MeV.
    const double GAMMA_CLUSTER_E_MIN_GEV = 0.200;

    // Simple TGEANT-MC-gamma <-> reconstructed-cluster matching, following
    // the existing PHAST ECAL MC-response example.
    const double GAMMA_MATCH_DX_CM = 5.0;
    const double GAMMA_MATCH_DY_CM = 5.0;

    const double INVALID = -9999.0;

    // ------------------------------------------------------------------------
    // Histograms / tree
    // ------------------------------------------------------------------------
    static bool first = true;

    static TH1D *h_cutflow = nullptr;

    static TH1D *h_E_mu_reco = nullptr;
    static TH1D *h_theta_mu_reco_z = nullptr;
    static TH1D *h_theta_mu_reco_beam = nullptr;
    static TH1D *h_Q2_reco = nullptr;
    static TH1D *h_vertex_z_reco = nullptr;
    static TH1D *h_track_chi2ndf = nullptr;
    static TH1D *h_vertex_chi2 = nullptr;

    static TH1D *h_E_mu_mc = nullptr;
    static TH1D *h_theta_mu_mc_z = nullptr;
    static TH1D *h_theta_mu_mc_beam = nullptr;
    static TH1D *h_Q2_mc = nullptr;
    static TH1D *h_vertex_z_mc = nullptr;

    static TH1D *h_dE_mu = nullptr;
    static TH1D *h_dE_mu_rel = nullptr;
    static TH1D *h_dtheta_mu = nullptr;
    static TH1D *h_dtheta_mu_rel = nullptr;
    static TH1D *h_dQ2 = nullptr;
    static TH1D *h_dQ2_rel = nullptr;

    static TH1D *h_n_gamma_mc_all = nullptr;
    static TH1D *h_n_gamma_mc_primary = nullptr;
    static TH1D *h_n_gamma_reco = nullptr;
    static TH1D *h_n_gamma_reco_200 = nullptr;

    static TH1D *h_E_gamma_mc = nullptr;
    static TH1D *h_theta_gamma_mc = nullptr;
    static TH1D *h_gamma_vertex_z_mc = nullptr;

    static TH1D *h_E_gamma_reco_all = nullptr;
    static TH1D *h_theta_gamma_reco_all = nullptr;

    static TH1D *h_gamma_match_dR = nullptr;
    static TH1D *h_dE_gamma = nullptr;
    static TH1D *h_dE_gamma_rel = nullptr;
    static TH1D *h_dtheta_gamma = nullptr;
    static TH1D *h_dx_gamma = nullptr;
    static TH1D *h_dy_gamma = nullptr;

    static TH1D *h_gamma_eff_E_den = nullptr;
    static TH1D *h_gamma_eff_E_num = nullptr;
    static TH1D *h_gamma_eff_theta_den = nullptr;
    static TH1D *h_gamma_eff_theta_num = nullptr;

    static TH2D *h_Egamma_vs_Emu = nullptr;
    static TH2D *h_Egamma_vs_Q2 = nullptr;
    static TH2D *h_thetagamma_vs_thetamu = nullptr;
    static TH2D *h_Egamma_mc_vs_reco = nullptr;

    static TTree *tree = nullptr;

    // ------------------------------------------------------------------------
    // Tree variables
    // ------------------------------------------------------------------------
    static Long64_t event_index;
    static int run;

    static int n_track_reco;
    static int n_vertex_reco;

    static int has_track;
    static int has_primary_vertex;
    static int has_muon_reco;
    static int has_muon_mc;
    static int final_selected;

    // RECO muon / vertex
    static double E_mu_reco;
    static double theta_mu_reco_z;
    static double theta_mu_reco_beam;
    static double Q2_reco;

    static double vx_reco;
    static double vy_reco;
    static double vz_reco;

    static double track_chi2;
    static int    track_ndf;
    static double track_chi2ndf;
    static double vertex_chi2;
    static int    vertex_nout;

    // TGEANT MC muon / vertex
    static double E_mu_mc;
    static double theta_mu_mc_z;
    static double theta_mu_mc_beam;
    static double Q2_mc;

    static double vx_mc;
    static double vy_mc;
    static double vz_mc;

    // RECO - TGEANT MC
    static double dE_mu;
    static double dE_mu_rel;
    static double dtheta_mu;
    static double dtheta_mu_rel;
    static double dQ2;
    static double dQ2_rel;

    // Photon information
    static int n_gamma_mc_all;
    static int n_gamma_mc_primary;

    static int has_primary_gamma_mc;
    static int i_primary_gamma_mc;

    static int n_gamma_reco;
    static int n_gamma_reco_200MeV;
    static int has_gamma_match;

    static double E_gamma_mc;
    static double theta_gamma_mc;
    static double phi_gamma_mc;

    static double vx_gamma_mc;
    static double vy_gamma_mc;
    static double vz_gamma_mc;

    static double E_gamma_reco;
    static double theta_gamma_reco;
    static double x_gamma_reco;
    static double y_gamma_reco;
    static double z_gamma_reco;

    static double x_gamma_mc_at_cluster;
    static double y_gamma_mc_at_cluster;

    static double dE_gamma;
    static double dE_gamma_rel;
    static double dtheta_gamma;
    static double dx_gamma;
    static double dy_gamma;
    static double dR_gamma;

    // Conversion diagnostic: any e+/e- TGEANT daughter of the primary gamma.
    static int gamma_conversion_candidate;
    static int gamma_conversion_n_electrons;
    static double gamma_conversion_z;

    // ------------------------------------------------------------------------
    // EXTENDED tree variables (see header comment for meaning and units)
    // ------------------------------------------------------------------------
    // Event identity
    static int spill;
    static int ev_in_spill;
    static int trig_mask;
    static Long64_t unique_ev_num;
    static int is_mc;
    static int mc_event_number;
    static std::string input_file;
    static int input_file_index;
    static Long64_t event_in_file;
    static std::string sample_tag;

    // Full MC truth
    static int mc_n_track;
    static int mc_n_vertex;
    static std::vector<int>    mc_g3pid, mc_pdg, mc_q;
    static std::vector<double> mc_E, mc_px, mc_py, mc_pz;
    static std::vector<int>    mc_vtx, mc_mother;
    static std::vector<float>  mc_vx, mc_vy, mc_vz;
    static std::vector<int>    mc_is_beam, mc_is_primary, mc_is_pileup;
    static std::vector<int>    mc_n_mchits, mc_reco_track, mc_clus;
    static std::vector<float>  mc_clus_dr;

    static std::vector<float>  mcv_x, mcv_y, mcv_z, mcv_t;
    static std::vector<int>    mcv_in_track, mcv_is_primary, mcv_n_out;

    static int mc_i_beam;
    static int mc_i_muon;
    static int mc_i_intvtx;
    static int mc_n_primary;

    static double mc_beam_E, mc_beam_px, mc_beam_py, mc_beam_pz;
    static int    mc_beam_flipped;
    static double mc_primvtx_x, mc_primvtx_y, mc_primvtx_z, mc_primvtx_t;
    static double mc_sumout_E, mc_sumout_px, mc_sumout_py, mc_sumout_pz;
    static double E_beam_mcmule_MC, Q2_mcmule_lep_MC, Q2_mcmule_had_MC;

    // Calorimeter clusters
    static int cl_n;
    static std::vector<float> cl_E, cl_Eerr, cl_E_uncorr;
    static std::vector<float> cl_x, cl_y, cl_z, cl_xerr, cl_yerr;
    static std::vector<float> cl_t, cl_chi2;
    static std::vector<int>   cl_ndf, cl_size, cl_ncells;
    static std::vector<int>   cl_calo, cl_ecal, cl_track, cl_charged;

    // Reconstructed vertices
    static int i_best_vertex;
    static std::vector<float> vtx_x, vtx_y, vtx_z, vtx_chi2;
    static std::vector<int>   vtx_ndf, vtx_nout, vtx_is_primary, vtx_is_best;
    static std::vector<int>   vtx_beam_track;

    // Reconstructed tracks (all)
    static std::vector<int>   trk_q, trk_has_mom, trk_nhits, trk_ndf;
    static std::vector<int>   trk_is_beam, trk_mc, trk_particle;
    static std::vector<float> trk_px, trk_py, trk_pz, trk_p;
    static std::vector<float> trk_x, trk_y, trk_z, trk_zfirst, trk_zlast;
    static std::vector<float> trk_chi2, trk_time, trk_time_sigma, trk_xx0;

    // Outgoing particles of the best primary vertex
    static std::vector<int>    out_particle, out_track, out_q, out_mc, out_clus;
    static std::vector<double> out_px, out_py, out_pz, out_p;

    // Reconstructed beam and scattered-muon candidate
    static int    beam_reco_track;
    static double beam_reco_E, beam_reco_px, beam_reco_py, beam_reco_pz;
    static int    mu_reco_particle;
    static int    mu_reco_track;
    static double mu_reco_px, mu_reco_py, mu_reco_pz;

    static std::string last_input_file;

    if (first) {
        // --------------------------------------------------------------------
        // Organize the user-analysis output in a clear ROOT directory hierarchy.
        // Keep the compact PRM tree directly in UserEvent300 so that the
        // production/merge validation path remains UserEvent300/PRM.
        // --------------------------------------------------------------------
        TDirectory* dUser = Phast::Ref().HistFileDir("UserEvent300");

        TDirectory* dSelection        = dUser->mkdir("00_EventSelection");
        TDirectory* dReco             = dUser->mkdir("01_CORAL_Reco");
        TDirectory* dMC               = dUser->mkdir("02_TGEANT_MC");
        TDirectory* dRecoVsMC         = dUser->mkdir("03_Reco_vs_TGEANT_MC");
        TDirectory* dPhotonMC         = dUser->mkdir("04_Photon_TGEANT_MC");
        TDirectory* dPhotonReco       = dUser->mkdir("05_Photon_CORAL_Reco");
        TDirectory* dPhotonMatching   = dUser->mkdir("06_Photon_Matching");
        TDirectory* dPhotonEfficiency = dUser->mkdir("07_Photon_Efficiency");
        TDirectory* dCorrelations     = dUser->mkdir("08_Correlations");

        // ---------------- efficiency / cut flow ----------------
        dSelection->cd();
        h_cutflow = new TH1D(
            "cutflow",
            "Event reconstruction / selection flow;stage;events",
            5, 0.5, 5.5
        );
        h_cutflow->GetXaxis()->SetBinLabel(1, "generated");
        h_cutflow->GetXaxis()->SetBinLabel(2, ">=1 reco track");
        h_cutflow->GetXaxis()->SetBinLabel(3, "primary vertex");
        h_cutflow->GetXaxis()->SetBinLabel(4, "reco muon");
        h_cutflow->GetXaxis()->SetBinLabel(5, "final selected");

        // ---------------- muon RECO ----------------
        dReco->cd();
        h_E_mu_reco = new TH1D(
            "E_mu_reco",
            "CORAL reco scattered muon energy;E_{#mu'}^{reco} [GeV];Events",
            180, 60.0, 105.0
        );

        h_theta_mu_reco_z = new TH1D(
            "theta_mu_reco_z",
            "CORAL reco muon LAB polar angle;#theta_{#mu',z}^{reco} [mrad];Events",
            250, 0.0, 5.0
        );

        h_theta_mu_reco_beam = new TH1D(
            "theta_mu_reco_beam",
            "CORAL reco muon angle to reconstructed beam;#theta_{#mu',beam}^{reco} [mrad];Events",
            250, 0.0, 5.0
        );

        h_Q2_reco = new TH1D(
            "Q2_reco",
            "CORAL reco Q^{2};Q^{2}_{reco} [GeV^{2}];Events",
            250, 0.0, 0.05
        );

        h_vertex_z_reco = new TH1D(
            "vertex_z_reco",
            "CORAL primary vertex z;z_{vtx}^{reco} [cm];Events",
            400, -400.0, 400.0
        );

        h_track_chi2ndf = new TH1D(
            "track_chi2ndf",
            "Scattered-muon track quality;#chi^{2}/ndf;Events",
            200, 0.0, 20.0
        );

        h_vertex_chi2 = new TH1D(
            "vertex_chi2",
            "Primary vertex quality;#chi^{2}_{vtx};Events",
            200, 0.0, 100.0
        );

        // ---------------- muon TGEANT MC ----------------
        dMC->cd();
        h_E_mu_mc = new TH1D(
            "E_mu_TGEANT_MC",
            "TGEANT MC scattered muon energy;E_{#mu'}^{MC} [GeV];Events",
            180, 60.0, 105.0
        );

        h_theta_mu_mc_z = new TH1D(
            "theta_mu_TGEANT_MC_z",
            "TGEANT MC muon LAB polar angle;#theta_{#mu',z}^{MC} [mrad];Events",
            250, 0.0, 5.0
        );

        h_theta_mu_mc_beam = new TH1D(
            "theta_mu_TGEANT_MC_beam",
            "TGEANT MC muon angle to TGEANT beam;#theta_{#mu',beam}^{MC} [mrad];Events",
            250, 0.0, 5.0
        );

        h_Q2_mc = new TH1D(
            "Q2_TGEANT_MC",
            "TGEANT MC Q^{2};Q^{2}_{MC} [GeV^{2}];Events",
            250, 0.0, 0.05
        );

        h_vertex_z_mc = new TH1D(
            "vertex_z_TGEANT_MC",
            "TGEANT MC interaction vertex z;z_{vtx}^{MC} [cm];Events",
            400, -400.0, 400.0
        );

        // ---------------- RECO - TGEANT MC ----------------
        dRecoVsMC->cd();
        h_dE_mu = new TH1D(
            "dE_mu",
            "Muon energy residual;E_{reco}-E_{MC} [GeV];Events",
            300, -5.0, 5.0
        );

        h_dE_mu_rel = new TH1D(
            "dE_mu_rel",
            "Relative muon energy residual;(E_{reco}-E_{MC})/E_{MC};Events",
            300, -0.05, 0.05
        );

        h_dtheta_mu = new TH1D(
            "dtheta_mu",
            "Muon angle residual;#theta_{reco,z}-#theta_{MC,z} [mrad];Events",
            400, -1.0, 1.0
        );

        h_dtheta_mu_rel = new TH1D(
            "dtheta_mu_rel",
            "Relative muon angle residual;(#theta_{reco,z}-#theta_{MC,z})/#theta_{MC,z};Events",
            400, -5.0, 5.0
        );

        h_dQ2 = new TH1D(
            "dQ2",
            "Q^{2} residual;Q^{2}_{reco}-Q^{2}_{MC} [GeV^{2}];Events",
            400, -0.01, 0.01
        );

        h_dQ2_rel = new TH1D(
            "dQ2_rel",
            "Relative Q^{2} residual;(Q^{2}_{reco}-Q^{2}_{MC})/Q^{2}_{MC};Events",
            400, -5.0, 5.0
        );

        // ---------------- photon TGEANT MC ----------------
        dPhotonMC->cd();

        h_n_gamma_mc_all = new TH1D(
            "n_gamma_TGEANT_MC_all",
            "All TGEANT MC photons per event;N_{#gamma}^{MC};Events",
            50, -0.5, 49.5
        );

        h_n_gamma_mc_primary = new TH1D(
            "n_gamma_TGEANT_MC_primary",
            "Primary radiative TGEANT MC photons per event;N_{#gamma,primary}^{MC};Events",
            10, -0.5, 9.5
        );

        // ---------------- photon CORAL reco ----------------
        dPhotonReco->cd();

        h_n_gamma_reco = new TH1D(
            "n_gamma_reco_candidates",
            "Neutral ECAL2 cluster candidates per event;N_{neutral cluster};Events",
            30, -0.5, 29.5
        );

        h_n_gamma_reco_200 = new TH1D(
            "n_gamma_reco_candidates_Egt200MeV",
            "Neutral ECAL2 cluster candidates with E>200 MeV;N_{neutral cluster};Events",
            30, -0.5, 29.5
        );

        // ---------------- photon TGEANT MC kinematics ----------------
        dPhotonMC->cd();

        h_E_gamma_mc = new TH1D(
            "E_gamma_TGEANT_MC",
            "Primary TGEANT MC photon energy;E_{#gamma}^{MC} [GeV];Events",
            200, 0.0, 100.0
        );

        h_theta_gamma_mc = new TH1D(
            "theta_gamma_TGEANT_MC",
            "Primary TGEANT MC photon polar angle;#theta_{#gamma}^{MC} [mrad];Events",
            300, 0.0, 20.0
        );

        h_gamma_vertex_z_mc = new TH1D(
            "vertex_z_gamma_TGEANT_MC",
            "Primary TGEANT MC photon production vertex z;z_{#gamma}^{MC} [cm];Events",
            400, -400.0, 400.0
        );

        // ---------------- photon CORAL reco kinematics ----------------
        dPhotonReco->cd();

        h_E_gamma_reco_all = new TH1D(
            "E_gamma_reco_candidates",
            "Neutral ECAL2 cluster energy;E_{cluster} [GeV];Clusters",
            200, 0.0, 100.0
        );

        h_theta_gamma_reco_all = new TH1D(
            "theta_gamma_reco_candidates",
            "Neutral ECAL2 cluster polar angle from reco vertex;#theta_{cluster} [mrad];Clusters",
            300, 0.0, 20.0
        );

        // ---------------- photon matching / residuals ----------------
        dPhotonMatching->cd();

        h_gamma_match_dR = new TH1D(
            "gamma_match_dR",
            "Best ECAL2 cluster - primary MC #gamma distance;#DeltaR [cm];Events",
            200, 0.0, 20.0
        );

        h_dE_gamma = new TH1D(
            "dE_gamma",
            "Photon energy residual;E_{cluster}-E_{#gamma}^{MC} [GeV];Matched events",
            300, -30.0, 30.0
        );

        h_dE_gamma_rel = new TH1D(
            "dE_gamma_rel",
            "Relative photon energy residual;(E_{cluster}-E_{#gamma}^{MC})/E_{#gamma}^{MC};Matched events",
            300, -2.0, 2.0
        );

        h_dtheta_gamma = new TH1D(
            "dtheta_gamma",
            "Photon angle residual;#theta_{cluster}-#theta_{#gamma}^{MC} [mrad];Matched events",
            400, -5.0, 5.0
        );

        h_dx_gamma = new TH1D(
            "dx_gamma",
            "Photon matching residual;X_{cluster}-X_{#gamma}^{MC} [cm];Matched events",
            200, -10.0, 10.0
        );

        h_dy_gamma = new TH1D(
            "dy_gamma",
            "Photon matching residual;Y_{cluster}-Y_{#gamma}^{MC} [cm];Matched events",
            200, -10.0, 10.0
        );

        // ---------------- photon matching efficiency ----------------
        dPhotonEfficiency->cd();

        h_gamma_eff_E_den = new TH1D(
            "gamma_eff_E_den",
            "Primary MC #gamma denominator;E_{#gamma}^{MC} [GeV];Events",
            100, 0.0, 100.0
        );

        h_gamma_eff_E_num = new TH1D(
            "gamma_eff_E_num",
            "Matched primary MC #gamma numerator;E_{#gamma}^{MC} [GeV];Events",
            100, 0.0, 100.0
        );

        h_gamma_eff_theta_den = new TH1D(
            "gamma_eff_theta_den",
            "Primary MC #gamma denominator;#theta_{#gamma}^{MC} [mrad];Events",
            100, 0.0, 20.0
        );

        h_gamma_eff_theta_num = new TH1D(
            "gamma_eff_theta_num",
            "Matched primary MC #gamma numerator;#theta_{#gamma}^{MC} [mrad];Events",
            100, 0.0, 20.0
        );

        // ---------------- correlations ----------------
        dCorrelations->cd();

        h_Egamma_vs_Emu = new TH2D(
            "Egamma_vs_Emu",
            "Primary MC #gamma energy vs CORAL reco muon energy;E_{#mu'}^{reco} [GeV];E_{#gamma}^{MC} [GeV]",
            120, 60.0, 105.0,
            120, 0.0, 100.0
        );

        h_Egamma_vs_Q2 = new TH2D(
            "Egamma_vs_Q2",
            "Primary MC #gamma energy vs CORAL reco Q^{2};Q^{2}_{reco} [GeV^{2}];E_{#gamma}^{MC} [GeV]",
            120, 0.0, 0.05,
            120, 0.0, 100.0
        );

        h_thetagamma_vs_thetamu = new TH2D(
            "thetagamma_vs_thetamu",
            "Primary MC #gamma angle vs CORAL reco muon angle;#theta_{#mu',z}^{reco} [mrad];#theta_{#gamma}^{MC} [mrad]",
            120, 0.0, 5.0,
            120, 0.0, 20.0
        );

        h_Egamma_mc_vs_reco = new TH2D(
            "Egamma_TGEANT_MC_vs_reco",
            "Matched photon energy response;E_{#gamma}^{MC} [GeV];E_{cluster}^{reco} [GeV]",
            120, 0.0, 100.0,
            120, 0.0, 100.0
        );

        // ---------------- compact analysis tree ----------------
        // Keep this directly in UserEvent300 for the existing path
        // UserEvent300/PRM used by the production and merge scripts.
        dUser->cd();

        tree = new TTree(
            "PRM",
            "Compact AMBER PRM TGEANT-MC / CORAL-reco analysis tree"
        );

        tree->Branch("event_index", &event_index, "event_index/L");
        tree->Branch("run", &run, "run/I");

        tree->Branch("n_track_reco", &n_track_reco, "n_track_reco/I");
        tree->Branch("n_vertex_reco", &n_vertex_reco, "n_vertex_reco/I");

        tree->Branch("has_track", &has_track, "has_track/I");
        tree->Branch("has_primary_vertex", &has_primary_vertex, "has_primary_vertex/I");
        tree->Branch("has_muon_reco", &has_muon_reco, "has_muon_reco/I");
        tree->Branch("has_muon_TGEANT_MC", &has_muon_mc, "has_muon_TGEANT_MC/I");
        tree->Branch("final_selected", &final_selected, "final_selected/I");

        tree->Branch("E_mu_reco", &E_mu_reco, "E_mu_reco/D");
        tree->Branch("theta_mu_reco_z_mrad", &theta_mu_reco_z, "theta_mu_reco_z_mrad/D");
        tree->Branch("theta_mu_reco_beam_mrad", &theta_mu_reco_beam, "theta_mu_reco_beam_mrad/D");
        tree->Branch("Q2_reco", &Q2_reco, "Q2_reco/D");

        tree->Branch("vx_reco_cm", &vx_reco, "vx_reco_cm/D");
        tree->Branch("vy_reco_cm", &vy_reco, "vy_reco_cm/D");
        tree->Branch("vz_reco_cm", &vz_reco, "vz_reco_cm/D");

        tree->Branch("track_chi2", &track_chi2, "track_chi2/D");
        tree->Branch("track_ndf", &track_ndf, "track_ndf/I");
        tree->Branch("track_chi2ndf", &track_chi2ndf, "track_chi2ndf/D");
        tree->Branch("vertex_chi2", &vertex_chi2, "vertex_chi2/D");
        tree->Branch("vertex_nout", &vertex_nout, "vertex_nout/I");

        tree->Branch("E_mu_TGEANT_MC", &E_mu_mc, "E_mu_TGEANT_MC/D");
        tree->Branch("theta_mu_TGEANT_MC_z_mrad", &theta_mu_mc_z, "theta_mu_TGEANT_MC_z_mrad/D");
        tree->Branch("theta_mu_TGEANT_MC_beam_mrad", &theta_mu_mc_beam, "theta_mu_TGEANT_MC_beam_mrad/D");
        tree->Branch("Q2_TGEANT_MC", &Q2_mc, "Q2_TGEANT_MC/D");

        tree->Branch("vx_TGEANT_MC_cm", &vx_mc, "vx_TGEANT_MC_cm/D");
        tree->Branch("vy_TGEANT_MC_cm", &vy_mc, "vy_TGEANT_MC_cm/D");
        tree->Branch("vz_TGEANT_MC_cm", &vz_mc, "vz_TGEANT_MC_cm/D");

        tree->Branch("dE_mu_reco_minus_MC", &dE_mu, "dE_mu_reco_minus_MC/D");
        tree->Branch("dE_mu_rel", &dE_mu_rel, "dE_mu_rel/D");
        tree->Branch("dtheta_mu_mrad", &dtheta_mu, "dtheta_mu_mrad/D");
        tree->Branch("dtheta_mu_rel", &dtheta_mu_rel, "dtheta_mu_rel/D");
        tree->Branch("dQ2", &dQ2, "dQ2/D");
        tree->Branch("dQ2_rel", &dQ2_rel, "dQ2_rel/D");

        tree->Branch("n_gamma_TGEANT_MC_all", &n_gamma_mc_all, "n_gamma_TGEANT_MC_all/I");
        tree->Branch("n_gamma_TGEANT_MC_primary", &n_gamma_mc_primary, "n_gamma_TGEANT_MC_primary/I");
        tree->Branch("has_primary_gamma_TGEANT_MC", &has_primary_gamma_mc, "has_primary_gamma_TGEANT_MC/I");
        tree->Branch("i_primary_gamma_TGEANT_MC", &i_primary_gamma_mc, "i_primary_gamma_TGEANT_MC/I");

        tree->Branch("n_gamma_reco_candidates", &n_gamma_reco, "n_gamma_reco_candidates/I");
        tree->Branch("n_gamma_reco_candidates_Egt200MeV", &n_gamma_reco_200MeV, "n_gamma_reco_candidates_Egt200MeV/I");
        tree->Branch("has_gamma_match", &has_gamma_match, "has_gamma_match/I");

        tree->Branch("E_gamma_TGEANT_MC", &E_gamma_mc, "E_gamma_TGEANT_MC/D");
        tree->Branch("theta_gamma_TGEANT_MC_mrad", &theta_gamma_mc, "theta_gamma_TGEANT_MC_mrad/D");
        tree->Branch("phi_gamma_TGEANT_MC", &phi_gamma_mc, "phi_gamma_TGEANT_MC/D");

        tree->Branch("vx_gamma_TGEANT_MC_cm", &vx_gamma_mc, "vx_gamma_TGEANT_MC_cm/D");
        tree->Branch("vy_gamma_TGEANT_MC_cm", &vy_gamma_mc, "vy_gamma_TGEANT_MC_cm/D");
        tree->Branch("vz_gamma_TGEANT_MC_cm", &vz_gamma_mc, "vz_gamma_TGEANT_MC_cm/D");

        tree->Branch("E_gamma_reco", &E_gamma_reco, "E_gamma_reco/D");
        tree->Branch("theta_gamma_reco_mrad", &theta_gamma_reco, "theta_gamma_reco_mrad/D");
        tree->Branch("x_gamma_reco_cm", &x_gamma_reco, "x_gamma_reco_cm/D");
        tree->Branch("y_gamma_reco_cm", &y_gamma_reco, "y_gamma_reco_cm/D");
        tree->Branch("z_gamma_reco_cm", &z_gamma_reco, "z_gamma_reco_cm/D");

        tree->Branch("x_gamma_TGEANT_MC_at_cluster_cm", &x_gamma_mc_at_cluster, "x_gamma_TGEANT_MC_at_cluster_cm/D");
        tree->Branch("y_gamma_TGEANT_MC_at_cluster_cm", &y_gamma_mc_at_cluster, "y_gamma_TGEANT_MC_at_cluster_cm/D");

        tree->Branch("dE_gamma", &dE_gamma, "dE_gamma/D");
        tree->Branch("dE_gamma_rel", &dE_gamma_rel, "dE_gamma_rel/D");
        tree->Branch("dtheta_gamma_mrad", &dtheta_gamma, "dtheta_gamma_mrad/D");
        tree->Branch("dx_gamma_cm", &dx_gamma, "dx_gamma_cm/D");
        tree->Branch("dy_gamma_cm", &dy_gamma, "dy_gamma_cm/D");
        tree->Branch("dR_gamma_cm", &dR_gamma, "dR_gamma_cm/D");

        tree->Branch("gamma_conversion_candidate", &gamma_conversion_candidate, "gamma_conversion_candidate/I");
        tree->Branch("gamma_conversion_n_electrons", &gamma_conversion_n_electrons, "gamma_conversion_n_electrons/I");
        tree->Branch("gamma_conversion_z_cm", &gamma_conversion_z, "gamma_conversion_z_cm/D");

        // ---------------- EXTENDED branches ----------------
        // Event identity
        tree->Branch("spill", &spill, "spill/I");
        tree->Branch("ev_in_spill", &ev_in_spill, "ev_in_spill/I");
        tree->Branch("trig_mask", &trig_mask, "trig_mask/I");
        tree->Branch("unique_ev_num", &unique_ev_num, "unique_ev_num/L");
        tree->Branch("is_mc", &is_mc, "is_mc/I");
        tree->Branch("mc_event_number", &mc_event_number, "mc_event_number/I");
        tree->Branch("input_file", &input_file);
        tree->Branch("input_file_index", &input_file_index, "input_file_index/I");
        tree->Branch("event_in_file", &event_in_file, "event_in_file/L");
        tree->Branch("sample_tag", &sample_tag);

        // Full MC truth
        tree->Branch("mc_n_track", &mc_n_track, "mc_n_track/I");
        tree->Branch("mc_n_vertex", &mc_n_vertex, "mc_n_vertex/I");
        tree->Branch("mc_g3pid", &mc_g3pid);
        tree->Branch("mc_pdg", &mc_pdg);
        tree->Branch("mc_q", &mc_q);
        tree->Branch("mc_E", &mc_E);
        tree->Branch("mc_px", &mc_px);
        tree->Branch("mc_py", &mc_py);
        tree->Branch("mc_pz", &mc_pz);
        tree->Branch("mc_vtx", &mc_vtx);
        tree->Branch("mc_mother", &mc_mother);
        tree->Branch("mc_vx", &mc_vx);
        tree->Branch("mc_vy", &mc_vy);
        tree->Branch("mc_vz", &mc_vz);
        tree->Branch("mc_is_beam", &mc_is_beam);
        tree->Branch("mc_is_primary", &mc_is_primary);
        tree->Branch("mc_is_pileup", &mc_is_pileup);
        tree->Branch("mc_n_mchits", &mc_n_mchits);
        tree->Branch("mc_reco_track", &mc_reco_track);
        tree->Branch("mc_clus", &mc_clus);
        tree->Branch("mc_clus_dr", &mc_clus_dr);

        tree->Branch("mcv_x", &mcv_x);
        tree->Branch("mcv_y", &mcv_y);
        tree->Branch("mcv_z", &mcv_z);
        tree->Branch("mcv_t", &mcv_t);
        tree->Branch("mcv_in_track", &mcv_in_track);
        tree->Branch("mcv_is_primary", &mcv_is_primary);
        tree->Branch("mcv_n_out", &mcv_n_out);

        tree->Branch("mc_i_beam", &mc_i_beam, "mc_i_beam/I");
        tree->Branch("mc_i_muon", &mc_i_muon, "mc_i_muon/I");
        tree->Branch("mc_i_intvtx", &mc_i_intvtx, "mc_i_intvtx/I");
        tree->Branch("mc_n_primary", &mc_n_primary, "mc_n_primary/I");

        tree->Branch("mc_beam_E", &mc_beam_E, "mc_beam_E/D");
        tree->Branch("mc_beam_px", &mc_beam_px, "mc_beam_px/D");
        tree->Branch("mc_beam_py", &mc_beam_py, "mc_beam_py/D");
        tree->Branch("mc_beam_pz", &mc_beam_pz, "mc_beam_pz/D");
        tree->Branch("mc_beam_flipped", &mc_beam_flipped, "mc_beam_flipped/I");

        tree->Branch("mc_primvtx_x", &mc_primvtx_x, "mc_primvtx_x/D");
        tree->Branch("mc_primvtx_y", &mc_primvtx_y, "mc_primvtx_y/D");
        tree->Branch("mc_primvtx_z", &mc_primvtx_z, "mc_primvtx_z/D");
        tree->Branch("mc_primvtx_t", &mc_primvtx_t, "mc_primvtx_t/D");

        tree->Branch("mc_sumout_E", &mc_sumout_E, "mc_sumout_E/D");
        tree->Branch("mc_sumout_px", &mc_sumout_px, "mc_sumout_px/D");
        tree->Branch("mc_sumout_py", &mc_sumout_py, "mc_sumout_py/D");
        tree->Branch("mc_sumout_pz", &mc_sumout_pz, "mc_sumout_pz/D");
        tree->Branch("E_beam_mcmule_MC", &E_beam_mcmule_MC, "E_beam_mcmule_MC/D");
        tree->Branch("Q2_mcmule_lep_MC", &Q2_mcmule_lep_MC, "Q2_mcmule_lep_MC/D");
        tree->Branch("Q2_mcmule_had_MC", &Q2_mcmule_had_MC, "Q2_mcmule_had_MC/D");

        // Calorimeter clusters
        tree->Branch("cl_n", &cl_n, "cl_n/I");
        tree->Branch("cl_E", &cl_E);
        tree->Branch("cl_Eerr", &cl_Eerr);
        tree->Branch("cl_E_uncorr", &cl_E_uncorr);
        tree->Branch("cl_x", &cl_x);
        tree->Branch("cl_y", &cl_y);
        tree->Branch("cl_z", &cl_z);
        tree->Branch("cl_xerr", &cl_xerr);
        tree->Branch("cl_yerr", &cl_yerr);
        tree->Branch("cl_t", &cl_t);
        tree->Branch("cl_chi2", &cl_chi2);
        tree->Branch("cl_ndf", &cl_ndf);
        tree->Branch("cl_size", &cl_size);
        tree->Branch("cl_ncells", &cl_ncells);
        tree->Branch("cl_calo", &cl_calo);
        tree->Branch("cl_ecal", &cl_ecal);
        tree->Branch("cl_track", &cl_track);
        tree->Branch("cl_charged", &cl_charged);

        // Reconstructed vertices
        tree->Branch("i_best_vertex", &i_best_vertex, "i_best_vertex/I");
        tree->Branch("vtx_x", &vtx_x);
        tree->Branch("vtx_y", &vtx_y);
        tree->Branch("vtx_z", &vtx_z);
        tree->Branch("vtx_chi2", &vtx_chi2);
        tree->Branch("vtx_ndf", &vtx_ndf);
        tree->Branch("vtx_nout", &vtx_nout);
        tree->Branch("vtx_is_primary", &vtx_is_primary);
        tree->Branch("vtx_is_best", &vtx_is_best);
        tree->Branch("vtx_beam_track", &vtx_beam_track);

        // Reconstructed tracks
        tree->Branch("trk_q", &trk_q);
        tree->Branch("trk_has_mom", &trk_has_mom);
        tree->Branch("trk_nhits", &trk_nhits);
        tree->Branch("trk_ndf", &trk_ndf);
        tree->Branch("trk_is_beam", &trk_is_beam);
        tree->Branch("trk_mc", &trk_mc);
        tree->Branch("trk_particle", &trk_particle);
        tree->Branch("trk_px", &trk_px);
        tree->Branch("trk_py", &trk_py);
        tree->Branch("trk_pz", &trk_pz);
        tree->Branch("trk_p", &trk_p);
        tree->Branch("trk_x", &trk_x);
        tree->Branch("trk_y", &trk_y);
        tree->Branch("trk_z", &trk_z);
        tree->Branch("trk_zfirst", &trk_zfirst);
        tree->Branch("trk_zlast", &trk_zlast);
        tree->Branch("trk_chi2", &trk_chi2);
        tree->Branch("trk_time", &trk_time);
        tree->Branch("trk_time_sigma", &trk_time_sigma);
        tree->Branch("trk_xx0", &trk_xx0);

        // Outgoing particles of the best primary vertex
        tree->Branch("out_particle", &out_particle);
        tree->Branch("out_track", &out_track);
        tree->Branch("out_q", &out_q);
        tree->Branch("out_mc", &out_mc);
        tree->Branch("out_clus", &out_clus);
        tree->Branch("out_px", &out_px);
        tree->Branch("out_py", &out_py);
        tree->Branch("out_pz", &out_pz);
        tree->Branch("out_p", &out_p);

        // Reconstructed beam and scattered-muon candidate
        tree->Branch("beam_reco_track", &beam_reco_track, "beam_reco_track/I");
        tree->Branch("beam_reco_E", &beam_reco_E, "beam_reco_E/D");
        tree->Branch("beam_reco_px", &beam_reco_px, "beam_reco_px/D");
        tree->Branch("beam_reco_py", &beam_reco_py, "beam_reco_py/D");
        tree->Branch("beam_reco_pz", &beam_reco_pz, "beam_reco_pz/D");
        tree->Branch("mu_reco_particle", &mu_reco_particle, "mu_reco_particle/I");
        tree->Branch("mu_reco_track", &mu_reco_track, "mu_reco_track/I");
        tree->Branch("mu_reco_px", &mu_reco_px, "mu_reco_px/D");
        tree->Branch("mu_reco_py", &mu_reco_py, "mu_reco_py/D");
        tree->Branch("mu_reco_pz", &mu_reco_pz, "mu_reco_pz/D");

        // Self-description stored next to the tree: calorimeter index -> name
        // (for cl_calo) and a format tag for downstream scripts.
        {
            std::ostringstream names;
            const PaSetup& setup = PaSetup::Ref();
            for (int ic = 0; ic < setup.NCalorimeter(); ++ic) {
                if (ic > 0) names << ";";
                names << ic << ":" << setup.Calorimeter(ic).Name();
            }
            TNamed caloNames("calorimeter_names", names.str().c_str());
            caloNames.Write();

            TNamed fmt("PRM_tree_format",
                       "u300 extended v1 (2026-12-19): event identity, full MC "
                       "truth, all calorimeter clusters, all tracks/vertices; "
                       "units GeV, cm, ns");
            fmt.Write();
        }

        first = false;
    }

    // ========================================================================
    // Reset one-event variables
    // ========================================================================
    static Long64_t counter = 0;
    event_index = counter++;
    run = e.RunNum();

    n_track_reco = e.NTrack();
    n_vertex_reco = e.NVertex();

    has_track = (n_track_reco > 0) ? 1 : 0;
    has_primary_vertex = 0;
    has_muon_reco = 0;
    has_muon_mc = 0;
    final_selected = 0;

    E_mu_reco = INVALID;
    theta_mu_reco_z = INVALID;
    theta_mu_reco_beam = INVALID;
    Q2_reco = INVALID;

    vx_reco = INVALID;
    vy_reco = INVALID;
    vz_reco = INVALID;

    track_chi2 = INVALID;
    track_ndf = -1;
    track_chi2ndf = INVALID;
    vertex_chi2 = INVALID;
    vertex_nout = -1;

    E_mu_mc = INVALID;
    theta_mu_mc_z = INVALID;
    theta_mu_mc_beam = INVALID;
    Q2_mc = INVALID;

    vx_mc = INVALID;
    vy_mc = INVALID;
    vz_mc = INVALID;

    dE_mu = INVALID;
    dE_mu_rel = INVALID;
    dtheta_mu = INVALID;
    dtheta_mu_rel = INVALID;
    dQ2 = INVALID;
    dQ2_rel = INVALID;

    n_gamma_mc_all = 0;
    n_gamma_mc_primary = 0;
    has_primary_gamma_mc = 0;
    i_primary_gamma_mc = -1;

    n_gamma_reco = 0;
    n_gamma_reco_200MeV = 0;
    has_gamma_match = 0;

    E_gamma_mc = INVALID;
    theta_gamma_mc = INVALID;
    phi_gamma_mc = INVALID;

    vx_gamma_mc = INVALID;
    vy_gamma_mc = INVALID;
    vz_gamma_mc = INVALID;

    E_gamma_reco = INVALID;
    theta_gamma_reco = INVALID;
    x_gamma_reco = INVALID;
    y_gamma_reco = INVALID;
    z_gamma_reco = INVALID;

    x_gamma_mc_at_cluster = INVALID;
    y_gamma_mc_at_cluster = INVALID;

    dE_gamma = INVALID;
    dE_gamma_rel = INVALID;
    dtheta_gamma = INVALID;
    dx_gamma = INVALID;
    dy_gamma = INVALID;
    dR_gamma = INVALID;

    gamma_conversion_candidate = 0;
    gamma_conversion_n_electrons = 0;
    gamma_conversion_z = INVALID;

    // Every input event corresponds to one generated / TGEANT event.
    h_cutflow->Fill(1.0);
    if (has_track) h_cutflow->Fill(2.0);

    // ========================================================================
    // TGEANT MC truth: find beam and primary outgoing muon independently of
    // CORAL reconstruction.
    // ========================================================================
    int iMCBeam = -1;

    for (int i = 0; i < e.NMCtrack(); ++i) {
        const PaMCtrack& mc = e.vMCtrack(i);
        if (mc.IsBeam()) {
            iMCBeam = i;
            break;
        }
    }

    int iMCMuon = -1;
    int iPrimaryMCVertex = -1;

    if (iMCBeam >= 0) {
        const PaMCtrack& mcBeam = e.vMCtrack(iMCBeam);
        const int beamPid = mcBeam.Pid();

        // Search for the primary outgoing muon: same muon PID as the beam,
        // produced at a vertex whose incoming track is the TGEANT beam, OR at
        // the beam's own vertex of origin. With TGEANT (ROOT-file generator)
        // input, CORAL attaches the beam and all generator particles to MC
        // vertex 0, which has no incoming track (CsGeant3.cc ~2467-2471); the
        // old condition alone therefore never found the muon and all
        // *_TGEANT_MC branches were -9999 (fixed 2026-12-19).
        const int beamVertex = mcBeam.iVertexOfOrigin();
        double bestMuonEnergy = -1.0;

        for (int i = 0; i < e.NMCtrack(); ++i) {
            if (i == iMCBeam) continue;

            const PaMCtrack& mc = e.vMCtrack(i);
            if (mc.Pid() != beamPid) continue;

            const int iv = mc.iVertexOfOrigin();
            if (iv < 0) continue;

            const PaMCvertex& mv = e.vMCvertex(iv);
            if (mv.iTrackOfOrigin() != iMCBeam && iv != beamVertex) continue;

            if (mc.E() > bestMuonEnergy) {
                bestMuonEnergy = mc.E();
                iMCMuon = i;
                iPrimaryMCVertex = iv;
            }
        }
    }

    // ========================================================================
    // TGEANT MC muon kinematics
    // ========================================================================
    TVector3 p3BeamMCphys;
    TVector3 p3MuonMC;

    if (iMCBeam >= 0 && iMCMuon >= 0) {
        const PaMCtrack& mcBeam = e.vMCtrack(iMCBeam);
        const PaMCtrack& mcMuon = e.vMCtrack(iMCMuon);

        p3BeamMCphys = mcBeam.Mom3();

        // In the tested AMBER mDST the beam MC 3-vector is stored with
        // negative pz although the physical incoming beam points along +z.
        if (p3BeamMCphys.Z() < 0.0) p3BeamMCphys *= -1.0;

        p3MuonMC = mcMuon.Mom3();

        TLorentzVector pBeamMC(
            p3BeamMCphys.X(), p3BeamMCphys.Y(), p3BeamMCphys.Z(), mcBeam.E()
        );

        TLorentzVector pMuonMC(
            p3MuonMC.X(), p3MuonMC.Y(), p3MuonMC.Z(), mcMuon.E()
        );

        has_muon_mc = 1;

        E_mu_mc = mcMuon.E();
        theta_mu_mc_z = p3MuonMC.Theta() * 1000.0;
        theta_mu_mc_beam = p3BeamMCphys.Angle(p3MuonMC) * 1000.0;
        Q2_mc = -(pBeamMC - pMuonMC).M2();

        if (iPrimaryMCVertex >= 0) {
            const PaMCvertex& mv = e.vMCvertex(iPrimaryMCVertex);
            vx_mc = mv.Pos(0);
            vy_mc = mv.Pos(1);
            vz_mc = mv.Pos(2);
            h_vertex_z_mc->Fill(vz_mc);
        }

        h_E_mu_mc->Fill(E_mu_mc);
        h_theta_mu_mc_z->Fill(theta_mu_mc_z);
        h_theta_mu_mc_beam->Fill(theta_mu_mc_beam);
        h_Q2_mc->Fill(Q2_mc);
    }

    // ========================================================================
    // TGEANT MC photons
    // ========================================================================
    double highestPrimaryGammaE = -1.0;

    for (int i = 0; i < e.NMCtrack(); ++i) {
        const PaMCtrack& mc = e.vMCtrack(i);
        if (mc.Pid() != 1) continue;  // gamma

        ++n_gamma_mc_all;

        const int iv = mc.iVertexOfOrigin();
        if (iv < 0) continue;

        bool isPrimaryGamma = false;

        // Primary photon = produced at the interaction vertex found above.
        // Only if no such vertex was found, fall back to "vertex whose incoming
        // track is the beam" (with TGEANT input that fallback picks beam
        // bremsstrahlung photons instead of the generator photon; fixed 2026-12-19).
        if (iPrimaryMCVertex >= 0 && iv == iPrimaryMCVertex) {
            isPrimaryGamma = true;
        } else if (iMCBeam >= 0 && iPrimaryMCVertex < 0) {
            const PaMCvertex& mv = e.vMCvertex(iv);
            if (mv.iTrackOfOrigin() == iMCBeam) isPrimaryGamma = true;
        }

        if (!isPrimaryGamma) continue;

        ++n_gamma_mc_primary;

        if (mc.E() > highestPrimaryGammaE) {
            highestPrimaryGammaE = mc.E();
            i_primary_gamma_mc = i;
        }
    }

    h_n_gamma_mc_all->Fill(n_gamma_mc_all);
    h_n_gamma_mc_primary->Fill(n_gamma_mc_primary);

    if (i_primary_gamma_mc >= 0) {
        const PaMCtrack& gammaMC = e.vMCtrack(i_primary_gamma_mc);
        has_primary_gamma_mc = 1;

        const TVector3 p3g = gammaMC.Mom3();

        E_gamma_mc = gammaMC.E();
        theta_gamma_mc = p3g.Theta() * 1000.0;
        phi_gamma_mc = p3g.Phi();

        const int ivg = gammaMC.iVertexOfOrigin();
        if (ivg >= 0) {
            const PaMCvertex& gv = e.vMCvertex(ivg);
            vx_gamma_mc = gv.Pos(0);
            vy_gamma_mc = gv.Pos(1);
            vz_gamma_mc = gv.Pos(2);
            h_gamma_vertex_z_mc->Fill(vz_gamma_mc);
        }

        h_E_gamma_mc->Fill(E_gamma_mc);
        h_theta_gamma_mc->Fill(theta_gamma_mc);
        h_gamma_eff_E_den->Fill(E_gamma_mc);
        h_gamma_eff_theta_den->Fill(theta_gamma_mc);

        // Simple conversion diagnostic from TGEANT genealogy.
        for (int i = 0; i < e.NMCtrack(); ++i) {
            const PaMCtrack& child = e.vMCtrack(i);

            if (child.iMotherTrack() != i_primary_gamma_mc) continue;
            if (child.Pid() != 2 && child.Pid() != 3) continue;  // e+, e-

            ++gamma_conversion_n_electrons;

            const int iv = child.iVertexOfOrigin();
            if (iv >= 0) {
                const double z = e.vMCvertex(iv).Pos(2);
                if (gamma_conversion_z == INVALID || z < gamma_conversion_z)
                    gamma_conversion_z = z;
            }
        }

        if (gamma_conversion_n_electrons > 0)
            gamma_conversion_candidate = 1;
    }

    // ========================================================================
    // CORAL reconstructed primary vertex and scattered muon
    // ========================================================================
    int iBestVtx = e.iBestPrimaryVertex();
    int iMuonOutParticle = -1;
    int iMuonOutTrack = -1;

    TLorentzVector pMuInReco;
    TLorentzVector pMuOutReco;

    if (iBestVtx >= 0) {
        has_primary_vertex = 1;
        h_cutflow->Fill(3.0);

        const PaVertex& v = e.vVertex(iBestVtx);

        vx_reco = v.Pos(0);
        vy_reco = v.Pos(1);
        vz_reco = v.Pos(2);
        vertex_chi2 = v.Chi2();
        vertex_nout = v.NOutParticles();

        h_vertex_z_reco->Fill(vz_reco);
        h_vertex_chi2->Fill(vertex_chi2);

        const int iBeamParticle = v.InParticle();

        if (iBeamParticle >= 0) {
            const PaParticle& beam = e.vParticle(iBeamParticle);
            const PaTPar& parBeam = beam.ParInVtx(iBestVtx);

            // Highest-momentum charged outgoing particle. This avoids
            // detector-dependent iMuPrim() calls in the PRM setup.
            double bestP = -1.0;

            for (int j = 0; j < v.NOutParticles(); ++j) {
                const int ip = v.iOutParticle(j);
                if (ip < 0) continue;

                const PaParticle& p = e.vParticle(ip);
                if (std::abs(p.Q()) != 1) continue;

                const PaTPar& par = p.ParInVtx(iBestVtx);

                if (par.Mom() > bestP) {
                    bestP = par.Mom();
                    iMuonOutParticle = ip;
                }
            }

            if (iMuonOutParticle >= 0) {
                const PaParticle& mu = e.vParticle(iMuonOutParticle);
                const PaTPar& parMu = mu.ParInVtx(iBestVtx);

                pMuInReco = parBeam.LzVec(M_mu);
                pMuOutReco = parMu.LzVec(M_mu);

                has_muon_reco = 1;
                h_cutflow->Fill(4.0);

                E_mu_reco = pMuOutReco.E();
                theta_mu_reco_z = pMuOutReco.Theta() * 1000.0;
                theta_mu_reco_beam =
                    pMuInReco.Vect().Angle(pMuOutReco.Vect()) * 1000.0;

                Q2_reco = PaAlgo::Q2(pMuInReco, pMuOutReco);

                h_E_mu_reco->Fill(E_mu_reco);
                h_theta_mu_reco_z->Fill(theta_mu_reco_z);
                h_theta_mu_reco_beam->Fill(theta_mu_reco_beam);
                h_Q2_reco->Fill(Q2_reco);

                iMuonOutTrack = mu.iTrack();

                if (iMuonOutTrack >= 0 && iMuonOutTrack < e.NTrack()) {
                    const PaTrack& tr = e.vTrack(iMuonOutTrack);
                    track_chi2 = tr.Chi2tot();
                    track_ndf = tr.Ndf();

                    if (track_ndf > 0)
                        track_chi2ndf = track_chi2 / double(track_ndf);

                    if (track_chi2ndf != INVALID)
                        h_track_chi2ndf->Fill(track_chi2ndf);
                }

                // Final LAB-angle analysis selection.
                if (theta_mu_reco_z >= THETA_FINAL_MIN_MRAD &&
                    theta_mu_reco_z <= THETA_FINAL_MAX_MRAD) {
                    final_selected = 1;
                    h_cutflow->Fill(5.0);
                }
            }
        }
    }

    // ========================================================================
    // Muon RECO - TGEANT MC residuals
    // ========================================================================
    if (has_muon_reco && has_muon_mc) {
        dE_mu = E_mu_reco - E_mu_mc;
        dtheta_mu = theta_mu_reco_z - theta_mu_mc_z;
        dQ2 = Q2_reco - Q2_mc;

        if (std::abs(E_mu_mc) > 0.0)
            dE_mu_rel = dE_mu / E_mu_mc;

        if (std::abs(theta_mu_mc_z) > 1e-12)
            dtheta_mu_rel = dtheta_mu / theta_mu_mc_z;

        if (std::abs(Q2_mc) > 1e-15)
            dQ2_rel = dQ2 / Q2_mc;

        h_dE_mu->Fill(dE_mu);
        h_dtheta_mu->Fill(dtheta_mu);
        h_dQ2->Fill(dQ2);

        if (dE_mu_rel != INVALID) h_dE_mu_rel->Fill(dE_mu_rel);
        if (dtheta_mu_rel != INVALID) h_dtheta_mu_rel->Fill(dtheta_mu_rel);
        if (dQ2_rel != INVALID) h_dQ2_rel->Fill(dQ2_rel);
    }

    // ========================================================================
    // Reconstructed photon candidates = neutral ECAL2 clusters
    // ========================================================================
    for (int i = 0; i < e.NCaloClus(); ++i) {
        const PaCaloClus& cl = e.vCaloClus(i);
        const std::string& name = cl.CalorimName();

        if (name.find(CALO_PREFIX) != 0) continue;
        if (cl.iTrack() >= 0) continue;

        ++n_gamma_reco;

        if (cl.E() >= GAMMA_CLUSTER_E_MIN_GEV)
            ++n_gamma_reco_200MeV;

        h_E_gamma_reco_all->Fill(cl.E());

        if (has_primary_vertex) {
            TVector3 direction(
                cl.X() - vx_reco,
                cl.Y() - vy_reco,
                cl.Z() - vz_reco
            );

            if (direction.Mag() > 0.0)
                h_theta_gamma_reco_all->Fill(direction.Theta() * 1000.0);
        }
    }

    h_n_gamma_reco->Fill(n_gamma_reco);
    h_n_gamma_reco_200->Fill(n_gamma_reco_200MeV);

    // ========================================================================
    // Match primary TGEANT MC photon to nearest neutral ECAL2 cluster.
    // The MC photon is extrapolated to each candidate cluster's own Z plane.
    // ========================================================================
    if (has_primary_gamma_mc) {
        const PaMCtrack& gammaMC = e.vMCtrack(i_primary_gamma_mc);
        PaTPar gammaPar = gammaMC.ParInVtx();

        int bestCluster = -1;
        double bestDR = 1e30;
        double bestDX = INVALID;
        double bestDY = INVALID;
        double bestXmc = INVALID;
        double bestYmc = INVALID;

        for (int i = 0; i < e.NCaloClus(); ++i) {
            const PaCaloClus& cl = e.vCaloClus(i);
            const std::string& name = cl.CalorimName();

            if (name.find(CALO_PREFIX) != 0) continue;
            if (cl.iTrack() >= 0) continue;
            if (gammaPar.Z() > cl.Z()) continue;  // no backward extrapolation

            PaTPar gammaAtCluster;
            gammaPar.ExtrapolateNeutral(cl.Z(), gammaAtCluster);

            const double xmc = gammaAtCluster.X();
            const double ymc = gammaAtCluster.Y();

            const double dx = cl.X() - xmc;
            const double dy = cl.Y() - ymc;
            const double dr = std::sqrt(dx*dx + dy*dy);

            if (dr < bestDR) {
                bestDR = dr;
                bestCluster = i;
                bestDX = dx;
                bestDY = dy;
                bestXmc = xmc;
                bestYmc = ymc;
            }
        }

        if (bestCluster >= 0) {
            h_gamma_match_dR->Fill(bestDR);

            if (std::abs(bestDX) <= GAMMA_MATCH_DX_CM &&
                std::abs(bestDY) <= GAMMA_MATCH_DY_CM) {

                const PaCaloClus& cl = e.vCaloClus(bestCluster);

                has_gamma_match = 1;

                E_gamma_reco = cl.E();
                x_gamma_reco = cl.X();
                y_gamma_reco = cl.Y();
                z_gamma_reco = cl.Z();

                x_gamma_mc_at_cluster = bestXmc;
                y_gamma_mc_at_cluster = bestYmc;

                dx_gamma = bestDX;
                dy_gamma = bestDY;
                dR_gamma = bestDR;

                dE_gamma = E_gamma_reco - E_gamma_mc;

                if (std::abs(E_gamma_mc) > 0.0)
                    dE_gamma_rel = dE_gamma / E_gamma_mc;

                if (has_primary_vertex) {
                    TVector3 gReco(
                        x_gamma_reco - vx_reco,
                        y_gamma_reco - vy_reco,
                        z_gamma_reco - vz_reco
                    );

                    if (gReco.Mag() > 0.0) {
                        theta_gamma_reco = gReco.Theta() * 1000.0;
                        dtheta_gamma = theta_gamma_reco - theta_gamma_mc;
                    }
                }

                h_dx_gamma->Fill(dx_gamma);
                h_dy_gamma->Fill(dy_gamma);
                h_dE_gamma->Fill(dE_gamma);

                if (dE_gamma_rel != INVALID)
                    h_dE_gamma_rel->Fill(dE_gamma_rel);

                if (dtheta_gamma != INVALID)
                    h_dtheta_gamma->Fill(dtheta_gamma);

                h_Egamma_mc_vs_reco->Fill(E_gamma_mc, E_gamma_reco);
                h_gamma_eff_E_num->Fill(E_gamma_mc);
                h_gamma_eff_theta_num->Fill(theta_gamma_mc);
            }
        }
    }

    // ========================================================================
    // NLO correlations
    // ========================================================================
    if (has_primary_gamma_mc && has_muon_reco) {
        h_Egamma_vs_Emu->Fill(E_mu_reco, E_gamma_mc);
        h_Egamma_vs_Q2->Fill(Q2_reco, E_gamma_mc);
        h_thetagamma_vs_thetamu->Fill(theta_mu_reco_z, theta_gamma_mc);
    }

    // ========================================================================
    // EXTENDED content: event identity, full MC truth, all clusters,
    // all vertices / tracks. Reuses iMCBeam, iBestVtx, iMuonOutParticle and
    // iMuonOutTrack from above; the MC interaction vertex is searched anew.
    // ========================================================================

    // ---------------- event identity ----------------
    spill = e.SpillNum();
    ev_in_spill = e.EvInSpill();
    trig_mask = e.TrigMask();
    unique_ev_num = e.UniqueEvNum();
    is_mc = e.IsMC() ? 1 : 0;
    mc_event_number = is_mc ? e.EvInSpill() : -1;

    {
        Phast& ph = Phast::Ref();
        input_file = (ph.in_file != nullptr) ? u300_BaseName(ph.in_file->GetName()) : std::string("");
        input_file_index = ph.ifile;
        sample_tag = (ph.NTextUserFlag() > 0) ? ph.TextUserFlag(0) : std::string("");
    }
    if (input_file != last_input_file) {
        last_input_file = input_file;
        event_in_file = 0;
    } else {
        ++event_in_file;
    }

    // ---------------- calorimeter clusters ----------------
    cl_n = e.NCaloClus();
    cl_E.clear(); cl_Eerr.clear(); cl_E_uncorr.clear();
    cl_x.clear(); cl_y.clear(); cl_z.clear(); cl_xerr.clear(); cl_yerr.clear();
    cl_t.clear(); cl_chi2.clear();
    cl_ndf.clear(); cl_size.clear(); cl_ncells.clear();
    cl_calo.clear(); cl_ecal.clear(); cl_track.clear(); cl_charged.clear();

    for (int i = 0; i < cl_n; ++i) {
        const PaCaloClus& cl = e.vCaloClus(i);
        const int itr = cl.iTrack();

        cl_E.push_back(cl.E());
        cl_Eerr.push_back(cl.Eerr());
        cl_E_uncorr.push_back(cl.Uncorr_E());
        cl_x.push_back(cl.X());
        cl_y.push_back(cl.Y());
        cl_z.push_back(cl.Z());
        cl_xerr.push_back(cl.Xerr());
        cl_yerr.push_back(cl.Yerr());
        cl_t.push_back(cl.HasTime() ? cl.Time() : float(INVALID));
        cl_chi2.push_back(cl.Chi2());
        cl_ndf.push_back(cl.Ndf());
        cl_size.push_back(cl.Size());
        cl_ncells.push_back(int(cl.vCellNumber().size()));
        cl_calo.push_back(cl.iCalorim());
        cl_ecal.push_back(u300_CaloId(cl.CalorimName()));
        cl_track.push_back(itr);
        cl_charged.push_back(itr >= 0 ? 1 : 0);
    }

    // ---------------- full MC truth ----------------
    mc_n_track = e.NMCtrack();
    mc_n_vertex = e.NMCvertex();

    mc_g3pid.clear(); mc_pdg.clear(); mc_q.clear();
    mc_E.clear(); mc_px.clear(); mc_py.clear(); mc_pz.clear();
    mc_vtx.clear(); mc_mother.clear();
    mc_vx.clear(); mc_vy.clear(); mc_vz.clear();
    mc_is_beam.clear(); mc_is_primary.clear(); mc_is_pileup.clear();
    mc_n_mchits.clear(); mc_reco_track.clear(); mc_clus.clear(); mc_clus_dr.clear();

    mcv_x.clear(); mcv_y.clear(); mcv_z.clear(); mcv_t.clear();
    mcv_in_track.clear(); mcv_is_primary.clear(); mcv_n_out.clear();

    // Robust search of the beam interaction vertex for the EXTENDED branches.
    // In TGEANT -> CORAL (CsGeant3::readTgeantKine) the beam is attached to
    // MC vertex 0 (the primary vertex, which has NO incoming track) and the
    // McMule final-state particles start at the same point, so they are
    // daughters of that same vertex. The legacy search above originally only
    // accepted vertices whose incoming track is the beam and therefore found no
    // muon for TGEANT input. Since 2026-12-19 the legacy search accepts both
    // topologies as well (same result as here); this block is kept so the
    // new branches do not depend on the legacy code.
    int iIntMuon = -1;
    int iIntVtx = -1;
    if (iMCBeam >= 0) {
        const PaMCtrack& mcBeam = e.vMCtrack(iMCBeam);
        const int beamVtx = mcBeam.iVertexOfOrigin();
        double bestE = -1.0;
        for (int i = 0; i < e.NMCtrack(); ++i) {
            if (i == iMCBeam) continue;
            const PaMCtrack& mc = e.vMCtrack(i);
            if (mc.Pid() != mcBeam.Pid()) continue;
            const int iv = mc.iVertexOfOrigin();
            if (iv < 0) continue;
            const bool fromBeamVtx = (iv == beamVtx);
            const bool fromBeamTrack = (e.vMCvertex(iv).iTrackOfOrigin() == iMCBeam);
            if (!fromBeamVtx && !fromBeamTrack) continue;
            if (mc.E() > bestE) {
                bestE = mc.E();
                iIntMuon = i;
                iIntVtx = iv;
            }
        }
    }

    mc_i_beam = iMCBeam;
    mc_i_muon = iIntMuon;
    mc_i_intvtx = iIntVtx;
    mc_n_primary = 0;

    mc_beam_E = INVALID; mc_beam_px = INVALID; mc_beam_py = INVALID; mc_beam_pz = INVALID;
    mc_beam_flipped = 0;
    mc_primvtx_x = INVALID; mc_primvtx_y = INVALID; mc_primvtx_z = INVALID; mc_primvtx_t = INVALID;
    mc_sumout_E = INVALID; mc_sumout_px = INVALID; mc_sumout_py = INVALID; mc_sumout_pz = INVALID;
    E_beam_mcmule_MC = INVALID; Q2_mcmule_lep_MC = INVALID; Q2_mcmule_had_MC = INVALID;

    for (int iv = 0; iv < mc_n_vertex; ++iv) {
        const PaMCvertex& mv = e.vMCvertex(iv);
        mcv_x.push_back(mv.Pos(0));
        mcv_y.push_back(mv.Pos(1));
        mcv_z.push_back(mv.Pos(2));
        mcv_t.push_back(mv.TimeOfFlight());
        mcv_in_track.push_back(mv.iTrackOfOrigin());
        mcv_is_primary.push_back(mv.IsPrimary() ? 1 : 0);
        mcv_n_out.push_back(mv.NMCtrack());
    }

    double sumE = 0.0, sumPx = 0.0, sumPy = 0.0, sumPz = 0.0;

    for (int i = 0; i < mc_n_track; ++i) {
        const PaMCtrack& mc = e.vMCtrack(i);
        const int iv = mc.iVertexOfOrigin();
        const bool isPrim = (iIntVtx >= 0 && iv == iIntVtx && i != iMCBeam);

        mc_g3pid.push_back(mc.Pid());
        mc_pdg.push_back(u300_G3toPDG(mc.Pid()));
        mc_q.push_back(mc.Q());
        mc_E.push_back(mc.E());
        mc_px.push_back(mc.Px());
        mc_py.push_back(mc.Py());
        mc_pz.push_back(mc.Pz());
        mc_vtx.push_back(iv);
        mc_mother.push_back(mc.iMotherTrack());

        if (iv >= 0) {
            const PaMCvertex& mv = e.vMCvertex(iv);
            mc_vx.push_back(mv.Pos(0));
            mc_vy.push_back(mv.Pos(1));
            mc_vz.push_back(mv.Pos(2));
        } else {
            mc_vx.push_back(INVALID);
            mc_vy.push_back(INVALID);
            mc_vz.push_back(INVALID);
        }

        mc_is_beam.push_back(mc.IsBeam() ? 1 : 0);
        mc_is_primary.push_back(isPrim ? 1 : 0);
        mc_is_pileup.push_back(mc.IsPileup() ? 1 : 0);
        mc_n_mchits.push_back(mc.NMCHits());
        mc_reco_track.push_back(mc.iTrack());

        if (isPrim) {
            ++mc_n_primary;
            sumE += mc.E();
            sumPx += mc.Px();
            sumPy += mc.Py();
            sumPz += mc.Pz();
        }

        // Nearest ECAL cluster for MC photons (straight-line extrapolation
        // from the vertex of origin to each cluster's z plane).
        int bestCl = -1;
        double bestDr = INVALID;
        if (mc.Pid() == 1 && iv >= 0 && mc.Pz() > 0.0) {
            const double x0 = e.vMCvertex(iv).Pos(0);
            const double y0 = e.vMCvertex(iv).Pos(1);
            const double z0 = e.vMCvertex(iv).Pos(2);
            double bestDr2 = 1e300;
            for (int ic = 0; ic < cl_n; ++ic) {
                const int ecal = cl_ecal[ic];
                if (ecal < 0 || ecal > 9) continue;   // ECALs only
                const double dz = cl_z[ic] - z0;
                if (dz <= 0.0) continue;
                const double xg = x0 + mc.Px() / mc.Pz() * dz;
                const double yg = y0 + mc.Py() / mc.Pz() * dz;
                const double dx = cl_x[ic] - xg;
                const double dy = cl_y[ic] - yg;
                const double dr2 = dx*dx + dy*dy;
                if (dr2 < bestDr2) {
                    bestDr2 = dr2;
                    bestCl = ic;
                }
            }
            if (bestCl >= 0) bestDr = std::sqrt(bestDr2);
        }
        mc_clus.push_back(bestCl);
        mc_clus_dr.push_back(float(bestDr));
    }

    if (mc_n_primary > 0) {
        mc_sumout_E = sumE;
        mc_sumout_px = sumPx;
        mc_sumout_py = sumPy;
        mc_sumout_pz = sumPz;

        // True McMule kinematics: the target proton is at rest, so the McMule
        // beam is the summed final state minus (M_p, 0, 0, 0).
        int iProton = -1;
        for (int i = 0; i < (int)mc_pdg.size(); ++i) {
            if (mc_pdg[i] == 2212 && mc_is_primary[i]) { iProton = i; break; }
        }
        if (iProton >= 0) {
            const double Ep = mc_E[iProton];
            const double pp2 = mc_px[iProton]*mc_px[iProton]
                             + mc_py[iProton]*mc_py[iProton]
                             + mc_pz[iProton]*mc_pz[iProton];
            const double Mp = std::sqrt(Ep*Ep - pp2);
            E_beam_mcmule_MC = sumE - Mp;
            Q2_mcmule_had_MC = 2.0 * Mp * (Ep - Mp);
            if (iIntMuon >= 0) {
                const TLorentzVector k(sumPx, sumPy, sumPz, sumE - Mp);
                const TLorentzVector kp(mc_px[iIntMuon], mc_py[iIntMuon],
                                        mc_pz[iIntMuon], mc_E[iIntMuon]);
                Q2_mcmule_lep_MC = -(k - kp).M2();
            }
        }
    }

    if (iMCBeam >= 0) {
        const PaMCtrack& mcBeam = e.vMCtrack(iMCBeam);
        double s = 1.0;
        if (mcBeam.Pz() < 0.0) {
            s = -1.0;
            mc_beam_flipped = 1;
        }
        mc_beam_E = mcBeam.E();
        mc_beam_px = s * mcBeam.Px();
        mc_beam_py = s * mcBeam.Py();
        mc_beam_pz = s * mcBeam.Pz();
    }

    if (iIntVtx >= 0) {
        const PaMCvertex& mv = e.vMCvertex(iIntVtx);
        mc_primvtx_x = mv.Pos(0);
        mc_primvtx_y = mv.Pos(1);
        mc_primvtx_z = mv.Pos(2);
        mc_primvtx_t = mv.TimeOfFlight();
    }

    // ---------------- reconstructed vertices ----------------
    i_best_vertex = iBestVtx;
    vtx_x.clear(); vtx_y.clear(); vtx_z.clear(); vtx_chi2.clear();
    vtx_ndf.clear(); vtx_nout.clear(); vtx_is_primary.clear(); vtx_is_best.clear();
    vtx_beam_track.clear();

    for (int iv = 0; iv < e.NVertex(); ++iv) {
        const PaVertex& v = e.vVertex(iv);
        vtx_x.push_back(v.X());
        vtx_y.push_back(v.Y());
        vtx_z.push_back(v.Z());
        vtx_chi2.push_back(v.Chi2());
        vtx_ndf.push_back(v.Ndf());
        vtx_nout.push_back(v.NOutParticles());
        vtx_is_primary.push_back(v.IsPrimary() ? 1 : 0);
        vtx_is_best.push_back(iv == iBestVtx ? 1 : 0);
        int ibt = -1;
        if (v.InParticle() >= 0) ibt = e.vParticle(v.InParticle()).iTrack();
        vtx_beam_track.push_back(ibt);
    }

    // ---------------- reconstructed tracks ----------------
    trk_q.clear(); trk_has_mom.clear(); trk_nhits.clear(); trk_ndf.clear();
    trk_is_beam.clear(); trk_mc.clear(); trk_particle.clear();
    trk_px.clear(); trk_py.clear(); trk_pz.clear(); trk_p.clear();
    trk_x.clear(); trk_y.clear(); trk_z.clear(); trk_zfirst.clear(); trk_zlast.clear();
    trk_chi2.clear(); trk_time.clear(); trk_time_sigma.clear(); trk_xx0.clear();

    for (int it = 0; it < e.NTrack(); ++it) {
        const PaTrack& tr = e.vTrack(it);
        const bool hasPar = (tr.NTPar() > 0);
        const bool hasMom = hasPar && tr.vTPar(0).HasMom();

        trk_q.push_back(tr.Q());
        trk_has_mom.push_back(hasMom ? 1 : 0);
        trk_nhits.push_back(tr.NHits());
        trk_ndf.push_back(tr.Ndf());
        trk_is_beam.push_back(tr.IsBeam() ? 1 : 0);
        trk_mc.push_back(tr.iMCtrack());
        trk_particle.push_back(tr.iParticle());

        if (hasMom) {
            const PaTPar& par = tr.vTPar(0);
            trk_px.push_back(par.Px());
            trk_py.push_back(par.Py());
            trk_pz.push_back(par.Pz());
            trk_p.push_back(par.Mom());
        } else {
            trk_px.push_back(INVALID);
            trk_py.push_back(INVALID);
            trk_pz.push_back(INVALID);
            trk_p.push_back(INVALID);
        }
        if (hasPar) {
            const PaTPar& par = tr.vTPar(0);
            trk_x.push_back(par.X());
            trk_y.push_back(par.Y());
            trk_z.push_back(par.Z());
        } else {
            trk_x.push_back(INVALID);
            trk_y.push_back(INVALID);
            trk_z.push_back(INVALID);
        }
        trk_zfirst.push_back(tr.ZFirst());
        trk_zlast.push_back(tr.ZLast());
        trk_chi2.push_back(tr.Chi2tot());
        trk_time.push_back(tr.MeanTime());
        trk_time_sigma.push_back(tr.SigmaTime());
        trk_xx0.push_back(tr.XX0());
    }

    // ---------------- best-primary-vertex particles ----------------
    out_particle.clear(); out_track.clear(); out_q.clear(); out_mc.clear(); out_clus.clear();
    out_px.clear(); out_py.clear(); out_pz.clear(); out_p.clear();

    beam_reco_track = -1;
    beam_reco_E = INVALID; beam_reco_px = INVALID; beam_reco_py = INVALID; beam_reco_pz = INVALID;

    if (iBestVtx >= 0) {
        const PaVertex& v = e.vVertex(iBestVtx);

        for (int j = 0; j < v.NOutParticles(); ++j) {
            const int ip = v.iOutParticle(j);
            if (ip < 0) continue;
            const PaParticle& p = e.vParticle(ip);
            const PaTPar& par = p.ParInVtx(iBestVtx);
            const int itr = p.iTrack();

            out_particle.push_back(ip);
            out_track.push_back(itr);
            out_q.push_back(p.Q());
            out_mc.push_back((itr >= 0 && itr < e.NTrack()) ? e.vTrack(itr).iMCtrack() : -1);
            out_clus.push_back(p.NCalorim() > 0 ? p.iCalorim(0) : -1);
            if (par.HasMom()) {
                out_px.push_back(par.Px());
                out_py.push_back(par.Py());
                out_pz.push_back(par.Pz());
                out_p.push_back(par.Mom());
            } else {
                out_px.push_back(INVALID);
                out_py.push_back(INVALID);
                out_pz.push_back(INVALID);
                out_p.push_back(INVALID);
            }
        }

        const int iBeamParticle = v.InParticle();
        if (iBeamParticle >= 0) {
            const PaParticle& beam = e.vParticle(iBeamParticle);
            const PaTPar& parBeam = beam.ParInVtx(iBestVtx);
            beam_reco_track = beam.iTrack();
            if (parBeam.HasMom()) {
                const TLorentzVector lb = parBeam.LzVec(M_mu);
                beam_reco_E = lb.E();
                beam_reco_px = lb.Px();
                beam_reco_py = lb.Py();
                beam_reco_pz = lb.Pz();
            }
        }
    }

    mu_reco_particle = iMuonOutParticle;
    mu_reco_track = iMuonOutTrack;
    mu_reco_px = INVALID; mu_reco_py = INVALID; mu_reco_pz = INVALID;
    if (has_muon_reco) {
        mu_reco_px = pMuOutReco.Px();
        mu_reco_py = pMuOutReco.Py();
        mu_reco_pz = pMuOutReco.Pz();
    }

    // Save one compact entry for EVERY input event. This is deliberate:
    // efficiencies and alternative cuts can be recomputed later without
    // rerunning CORAL/PHAST.
    tree->Fill();
    Phast::Ref().h_file = tree->GetCurrentFile();
}
