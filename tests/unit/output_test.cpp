// AMPTGenesis::output_to_file: the grid header and the eccentricities it writes.
#include "ag_test_helpers.h"

namespace {

/// Reads "eps2=..." style values from the line of the output that starts with prefix.
std::map<int, double> eccentricities(const std::string& path, const std::string& prefix) {
  std::ifstream f(path);
  std::string line;
  std::map<int, double> eps;
  while (std::getline(f, line)) {
    if (line.rfind(prefix, 0) != 0) continue;
    std::istringstream is(line.substr(prefix.size()));
    std::string tok;
    while (is >> tok) {
      auto eq = tok.find('=');
      if (tok.rfind("eps", 0) == 0 && eq != std::string::npos)
        eps[std::stoi(tok.substr(3, eq - 3))] = std::stod(tok.substr(eq + 1));
    }
  }
  return eps;
}

struct Fixture {
  AMPTGenesis ag;
  explicit Fixture(int nx, int ny, int neta, double Lx, double Ly, double Leta) {
    ag.nx = nx;
    ag.ny = ny;
    ag.neta = neta;
    ag.Lx = Lx;
    ag.Ly = Ly;
    ag.Leta = Leta;
    const size_t n = static_cast<size_t>(nx) * ny * neta;
    for (auto* v : {&ag.final_energy_density, &ag.final_ux, &ag.final_uy, &ag.final_un, &ag.final_Pi,
                    &ag.final_pixx, &ag.final_pixy, &ag.final_pixn, &ag.final_piyy, &ag.final_piyn,
                    &ag.final_pinn, &ag.final_rhob, &ag.final_rhoe, &ag.final_rhos})
      v->assign(n, 0.0);
  }
  size_t index(int ix, int iy, int ie) const {
    return static_cast<size_t>(ag.ny * ag.neta) * ix + static_cast<size_t>(ag.neta) * iy + ie;
  }
};

// An elliptic Gaussian, off centre: eps_2 = (sx^2 - sy^2)/(sx^2 + sy^2),
// eps_4 = 3 (sx^2 - sy^2)^2 / (3 sx^4 + 2 sx^2 sy^2 + 3 sy^4), odd harmonics zero.
// The values are written with 6 significant digits: that is the comparison's precision.
TEST(Output, EccentricitiesOfAnEllipticGaussian) {
  Fixture f(161, 161, 3, 16.0, 16.0, 2.0);
  const double sx = 1.2, sy = 0.8, x0 = 0.4, y0 = -0.3;
  const double dx = 0.1, dy = 0.1;
  for (int ix = 0; ix < 161; ++ix)
    for (int iy = 0; iy < 161; ++iy)
      for (int ie = 0; ie < 3; ++ie) {
        const double x = ix * dx - 8.0 - x0, y = iy * dy - 8.0 - y0;
        f.ag.final_energy_density[f.index(ix, iy, ie)] =
            10.0 * std::exp(-0.5 * (x * x / (sx * sx) + y * y / (sy * sy)));
      }
  f.ag.energy_density_cutoff = 1e30;  // write no cell, only the header
  f.ag.output_file_path = ag_test::scratch("ecc") + "/out.dat";
  testing::internal::CaptureStdout();
  f.ag.output_to_file();
  testing::internal::GetCapturedStdout();

  const double a = sx * sx, b = sy * sy;
  const double eps2 = (a - b) / (a + b), eps4 = 3 * (a - b) * (a - b) / (3 * a * a + 2 * a * b + 3 * b * b);
  for (const std::string prefix : {"# eps_n_eta_integrated", "# eps_n_midrapidity"}) {
    auto eps = eccentricities(f.ag.output_file_path, prefix);
    ASSERT_EQ(eps.size(), 4u) << prefix;
    EXPECT_NEAR(eps[2], eps2, 1e-5 * eps2) << prefix;
    EXPECT_NEAR(eps[4], eps4, 1e-5 * eps4) << prefix;
    EXPECT_NEAR(eps[3], 0.0, 1e-6) << prefix;
    EXPECT_NEAR(eps[5], 0.0, 1e-6) << prefix;
  }
}

TEST(Output, FirstLineDescribesTheGrid) {
  Fixture f(5, 7, 9, 4.0, 6.0, 8.0);
  f.ag.energy_density_cutoff = 0.15;
  f.ag.output_file_path = ag_test::scratch("header") + "/out.dat";
  testing::internal::CaptureStdout();
  f.ag.output_to_file();
  testing::internal::GetCapturedStdout();
  std::ifstream in(f.ag.output_file_path);
  std::string tag;
  double dx, dy, deta, zero, xmin, ymin, etamin;
  in >> tag >> dx >> dy >> deta >> zero >> xmin >> ymin >> etamin;
  EXPECT_EQ(tag, "#0");
  EXPECT_DOUBLE_EQ(dx, 1.0);
  EXPECT_DOUBLE_EQ(dy, 1.0);
  EXPECT_DOUBLE_EQ(deta, 1.0);
  EXPECT_DOUBLE_EQ(xmin, -2.0);
  EXPECT_DOUBLE_EQ(ymin, -3.0);
  EXPECT_DOUBLE_EQ(etamin, -4.0);
}

TEST(Output, OnlyCellsAboveTheCutoffAreWritten) {
  Fixture f(3, 3, 3, 2.0, 2.0, 2.0);
  f.ag.energy_density_cutoff = 0.15;
  f.ag.final_energy_density[f.index(1, 1, 1)] = 2.0;
  f.ag.final_energy_density[f.index(0, 2, 1)] = 0.16;
  f.ag.final_energy_density[f.index(2, 0, 0)] = 0.15;  // equal to the cutoff: not written
  f.ag.final_rhob[f.index(1, 1, 1)] = 0.5;
  f.ag.output_file_path = ag_test::scratch("cutoff") + "/out.dat";
  testing::internal::CaptureStdout();
  f.ag.output_to_file();
  testing::internal::GetCapturedStdout();
  auto rows = ag_test::read_rows(f.ag.output_file_path);
  ASSERT_EQ(rows.size(), 2u);
  for (const auto& r : rows) EXPECT_EQ(r.size(), 17u);
  // x y eta e rhoB rhoS rhoQ ux uy ueta P_eff ...: the centre cell
  const auto& c = rows[1];
  EXPECT_DOUBLE_EQ(c[0], 0.0);
  EXPECT_DOUBLE_EQ(c[3], 2.0);
  EXPECT_DOUBLE_EQ(c[4], 0.5);
  EXPECT_NEAR(c[10], 2.0 / 3.0, 1e-8);  // P_eff = e/3 + Pi, Pi = 0
}

}  // namespace
