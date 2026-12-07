// Read McMule .mme event files (Fortran unformatted, written with generator flag 'T') and summarise
// the photon content per decade of the lab photon energy (2026-12-07).
//
// Format (mcio.f95, mme_version 1): header records "McMuleEve", version, sha, pieces, 5 x (name, value);
// per event: record (nev int32, nparticles int32, haswgt logical4), record (vecs 4 x n doubles, weights).
// Particles (mp2mp): 1 mu in, 2 p in, 3 mu out, 4 p out, 5 photon (zero vector if none); momenta in MeV, CMS.
//
// Usage: mme_photon_summary file1.mme [file2.mme ...]
// Prints per file and summed: events, sum w, sum |w|, negative events, and per decade E_gamma(lab):
// number of photon events and sum of their weights. Lab boost along +z with the fixed 100-GeV beta (no beam spread).
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static const double BETA = 0.9907039432270467, GAMMA = 7.351014475462964;
static const int NDEC = 8;  // decades log10(E/MeV) from -2 to 6

struct Sum {
  long long nev = 0, nneg = 0, nph[NDEC] = {0};
  double swq[12] = {0}, sw2q[12] = {0}; long long nq[12] = {0};
  double wmax = 0, sw = 0, saw = 0, swph[NDEC] = {0}, sw2ph[NDEC] = {0};
  void add(const Sum &o) {
    nev += o.nev; nneg += o.nneg; sw += o.sw; saw += o.saw;
    for (int i = 0; i < 12; ++i) { swq[i] += o.swq[i]; sw2q[i] += o.sw2q[i]; nq[i] += o.nq[i]; }
    for (int i = 0; i < NDEC; ++i) { nph[i] += o.nph[i]; swph[i] += o.swph[i]; sw2ph[i] += o.sw2ph[i]; }
  }
};

static bool readRecord(std::ifstream &f, std::vector<char> &buf) {
  int32_t n1, n2;
  if (!f.read(reinterpret_cast<char *>(&n1), 4)) return false;
  buf.resize(n1);
  f.read(buf.data(), n1);
  f.read(reinterpret_cast<char *>(&n2), 4);
  if (!f || n1 != n2) throw std::runtime_error("corrupt record");
  return true;
}

static void print(const std::string &name, const Sum &s) {
  std::printf("%s\n  events %lld  sum_w %.6e  sum_|w| %.6e  negative %lld  max_|w| %.6e\n", name.c_str(), s.nev, s.sw, s.saw, s.nneg, s.wmax);
  for (int i = 0; i < 12; ++i)
    if (s.nq[i])
      std::printf("  Q2 1e%.1f GeV2: events %10lld  sum_w %.6e  rel_err %.4f\n", -6 + 0.5 * i, s.nq[i], s.swq[i], std::sqrt(s.sw2q[i]) / std::fabs(s.swq[i]));
  for (int i = 0; i < NDEC; ++i)
    if (s.nph[i])
      std::printf("  E_lab 1e%+d..1e%+d MeV: photon events %10lld  sum_w %.6e  fraction %.4e +- %.1f %%\n", i - 2, i - 1,
                  s.nph[i], s.swph[i], s.swph[i] / s.sw, 100. * std::sqrt(s.sw2ph[i]) / std::fabs(s.swph[i]));
}

int main(int argc, char **argv) {
  Sum total;
  std::vector<char> buf;
  for (int a = 1; a < argc; ++a) {
    std::ifstream f(argv[a], std::ios::binary);
    if (!f) { std::cerr << "cannot open " << argv[a] << "\n"; return 1; }
    for (int h = 0; h < 9; ++h) readRecord(f, buf);  // header
    Sum s;
    while (readRecord(f, buf)) {
      const int32_t *hd = reinterpret_cast<const int32_t *>(buf.data());
      const int n = hd[1];
      readRecord(f, buf);
      const double *v = reinterpret_cast<const double *>(buf.data());
      const int nd = buf.size() / 8;
      const double w = v[4 * n];
      (void)nd;
      s.nev++; s.sw += w; s.saw += std::fabs(w); if (std::fabs(w) > s.wmax) s.wmax = std::fabs(w); if (w < 0) s.nneg++;
      {  // Q^2 = -(k - k')^2 from the muon (particles 1 and 3), in GeV^2; half-decade bins from 1e-6
        double d0 = v[3] - v[11], d1 = v[0] - v[8], d2 = v[1] - v[9], d3 = v[2] - v[10];
        double q2 = -(d0 * d0 - d1 * d1 - d2 * d2 - d3 * d3) * 1e-6;
        int b = q2 > 0 ? static_cast<int>(std::floor(2 * (std::log10(q2) + 6))) : -1;
        if (b >= 0 && b < 12) { s.swq[b] += w; s.sw2q[b] += w * w; s.nq[b]++; }
      }
      if (n >= 5) {
        const double pz = v[4 * 4 + 2], e = v[4 * 4 + 3];
        if (e > 0) {
          const double elab = GAMMA * (e + BETA * pz);
          int d = static_cast<int>(std::floor(std::log10(elab))) + 2;
          if (d >= 0 && d < NDEC) { s.nph[d]++; s.swph[d] += w; s.sw2ph[d] += w * w; }
        }
      }
    }
    print(argv[a], s);
    total.add(s);
  }
  if (argc > 2) print("TOTAL", total);
  return 0;
}
