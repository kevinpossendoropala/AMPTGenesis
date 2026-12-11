// Helpers shared by the AMPT-Genesis tests.
//
// The code has no library: src/main.cpp includes src/AMPTGenesis.cpp, which
// includes the smearer, the Landau matching and the parton classes. Each test
// program does the same, once, through this header.
#pragma once

#include "AMPTGenesis.cpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <vector>

namespace ag_test {

namespace fs = std::filesystem;

/// An empty directory under the test's working directory.
inline std::string scratch(const std::string& name) {
  fs::path p = fs::current_path() / name;
  fs::remove_all(p);
  fs::create_directories(p);
  return p.string();
}

/// One line of an AMPT parton file: pid px py pz m x y z t.
struct Record {
  int pid;
  double px, py, pz, m, x, y, z, t;
};

/// One parton-parton collision of parton-collisionsHistory.dat. Partons are
/// numbered from 1, as in the file.
struct Collision {
  int i1, i2;
  Record in1, in2, out1, out2;
};

inline std::string format(const Record& r) {
  char buf[256];
  std::snprintf(buf, sizeof buf, "%6d %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g", r.pid, r.px, r.py,
                r.pz, r.m, r.x, r.y, r.z, r.t);
  return buf;
}

/// Writes the three files AMPT-Genesis reads (ampt.dat, parton-initial-afterPropagation.dat,
/// parton-collisionsHistory.dat), with the header layout of AMPT's own output.
inline void write_ampt_event(const std::string& dir, const std::vector<Record>& initial,
                             const std::vector<Collision>& collisions, double b = 2.0, int npart_proj = 3,
                             int npart_targ = 4) {
  {
    std::ofstream f(dir + "/ampt.dat");
    f << "      1      1     10    " << b << "        " << npart_proj << "   " << npart_targ
      << "   1   2   1   3      0.0000\n";
    f << "  2212    0.000    0.000  -99.9  0.940    0.0    0.0    0.0     0.20\n";
  }
  {
    std::ofstream f(dir + "/parton-initial-afterPropagation.dat");
    f << "           1           0         " << initial.size() << "          32         204         266          30\n";
    for (const auto& r : initial) f << format(r) << "\n";
  }
  {
    std::ofstream f(dir + "/parton-collisionsHistory.dat");
    f << "           1         " << initial.size() << "\n";
    for (const auto& c : collisions) {
      f << " event,miss,iscat,jscat=           1           0          " << c.i1 << "           " << c.i2 << "\n";
      f << format(c.in1) << "\n" << format(c.in2) << "\n" << format(c.out1) << "\n" << format(c.out2) << "\n";
    }
  }
}

/// The deposition kernel of AMPTSmearer::fill_Tmunu written out again from its
/// definition (a cubic B-spline of support 2 sigma, normalised in 1D and in 2D),
/// so that the tests compare the code with an independent copy of the formula.
inline double spline_shape(double q) {
  q = std::fabs(q);
  if (q <= 1.0) return std::pow(2.0 - q, 3) - 4.0 * std::pow(1.0 - q, 3);
  if (q <= 2.0) return std::pow(2.0 - q, 3);
  return 0.0;
}
inline double kernel_1d(double d, double sigma) { return spline_shape(d / sigma) / (6.0 * sigma); }
inline double kernel_2d(double r, double sigma) {
  return 5.0 / (14.0 * M_PI * sigma * sigma) * spline_shape(r / sigma);
}

/// A grid and smearing setup, small enough for a test.
struct Grid {
  int nx = 41, ny = 41, neta = 41;
  double Lx = 8.0, Ly = 8.0, Leta = 8.0;  // dx = dy = deta = 0.2
  double sigma_r = 0.6, sigma_eta = 0.6;   // sigma / spacing = 3
  double tau0 = 0.4, K = 1.7;
  std::string coordinates = "hyperbolic";
  double dx() const { return Lx / (nx - 1); }
  double dy() const { return Ly / (ny - 1); }
  double deta() const { return Leta / (neta - 1); }
  double x(int i) const { return i * dx() - Lx * .5; }
  double y(int i) const { return i * dy() - Ly * .5; }
  double eta(int i) const { return i * deta() - Leta * .5; }
  double cell() const { return dx() * dy() * deta(); }
  AMPTSmearer smearer(const std::string& path = ".") const {
    return AMPTSmearer(path, K, nx, ny, neta, Lx, Ly, Leta, sigma_r, sigma_eta, tau0, 1.0, 1.0, coordinates);
  }
};

/// Energy on the grid: sum of T^{tau mu} n_mu over the tau0 surface (hyperbolic),
/// or of T^{tt} (cartesian), as AMPTGenesis::run_genesis computes it.
inline double grid_energy(const AMPTSmearer& s, const Grid& g) {
  double E = 0.0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const auto& T = s.Tmunu[ix][iy][ie];
        if (g.coordinates == "hyperbolic")
          E += (T[0][0] * std::cosh(g.eta(ie)) + g.tau0 * T[0][3] * std::sinh(g.eta(ie))) * g.cell() * g.tau0;
        else
          E += T[0][0] * g.cell();
      }
  return E;
}

/// A conserved charge on the grid: sum of j^tau tau0 dx dy deta (hyperbolic).
inline double grid_charge(const boost::multi_array<double, 3>& j0, const Grid& g) {
  double Q = 0.0;
  const double jac = (g.coordinates == "hyperbolic") ? g.tau0 : 1.0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) Q += j0[ix][iy][ie] * g.cell() * jac;
  return Q;
}

/// Runs a shell command and returns its exit status; stdout and stderr go to *output.
inline int run(const std::string& cmd, std::string* output = nullptr) {
  std::string full = cmd + " 2>&1";
  FILE* p = popen(full.c_str(), "r");
  if (!p) return -1;
  std::string out;
  char buf[4096];
  while (size_t n = fread(buf, 1, sizeof buf, p)) out.append(buf, n);
  int status = pclose(p);
  if (output) *output = out;
  return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}

/// Writes an AMPT-Genesis configuration file from section -> (key -> value).
inline std::string write_config(const std::string& path,
                                const std::map<std::string, std::map<std::string, std::string>>& sections) {
  std::ofstream f(path);
  for (const auto& [section, keys] : sections) {
    f << "[" << section << "]\n";
    for (const auto& [k, v] : keys) f << k << " = " << v << "\n";
  }
  return path;
}

/// Reads the numeric rows of an AMPT-Genesis output file (comment lines skipped).
inline std::vector<std::vector<double>> read_rows(const std::string& path) {
  std::vector<std::vector<double>> rows;
  std::ifstream f(path);
  std::string line;
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    std::vector<double> row;
    double v;
    while (is >> v) row.push_back(v);
    rows.push_back(row);
  }
  return rows;
}

}  // namespace ag_test
