// Landau matching (Hydrodynamizer::diagonalize) and the energy integral of
// AMPTGenesis::global_conservation_law.
//
// diagonalize() works in single precision (ROOT's TMatrixF / TMatrixFSym), so the
// comparisons below allow single-precision round-off: kFloat, relative.
#include "ag_test_helpers.h"

namespace {

using ag_test::Grid;

constexpr double kFloat = 1e-5;

using Vec4 = std::array<double, 4>;

/// Contravariant inverse metric of Milne coordinates at proper time tau.
Vec4 ginv(double tau) { return {1.0, -1.0, -1.0, -1.0 / (tau * tau)}; }

/// T^{mu nu} = (e + p) u^mu u^nu - p g^{mu nu} + pi^{mu nu}, on a 1x1x1 grid.
boost::multi_array<Mat4x4, 3> one_cell(double e, double p, const Vec4& u, double tau,
                                       const Mat4x4& pi = Mat4x4{}) {
  boost::multi_array<Mat4x4, 3> T(boost::extents[1][1][1]);
  const Vec4 g = ginv(tau);
  for (int mu = 0; mu < 4; ++mu)
    for (int nu = 0; nu < 4; ++nu)
      T[0][0][0][mu][nu] = (e + p) * u[mu] * u[nu] - (mu == nu ? p * g[mu] : 0.0) + pi[mu][nu];
  return T;
}

HydroTmunu match(const boost::multi_array<Mat4x4, 3>& T, double tau) {
  testing::internal::CaptureStdout();
  Hydrodynamizer h(T, tau, 1, 1, 1, "hyperbolic");
  h.diagonalize();
  std::string out = testing::internal::GetCapturedStdout();
  EXPECT_EQ(out.find("WARNING"), std::string::npos) << out;
  EXPECT_EQ(out.find("failed"), std::string::npos) << out;
  return h.TmunuOut[0][0][0];
}

TEST(Landau, IdealFluidAtRest) {
  const double tau = 0.4, e = 5.0, p = e / 3.0;
  auto out = match(one_cell(e, p, {1, 0, 0, 0}, tau), tau);
  EXPECT_NEAR(out.eps, e, kFloat * e);
  EXPECT_NEAR(out.Tr, e - 3 * p, kFloat * e);
  for (double ui : out.u) EXPECT_NEAR(ui, 0.0, kFloat);
  for (double pi : {out.pitautau, out.pitaux, out.pixx, out.pixy, out.piyy, out.pietaeta * tau * tau})
    EXPECT_NEAR(pi, 0.0, kFloat * e);
}

TEST(Landau, MovingIdealFluid) {
  const double tau = 0.4, e = 3.0, p = 0.8;
  const double ux = 0.3, uy = -0.2, ueta = 0.5;  // u^eta in 1/fm
  const double ut = std::sqrt(1 + ux * ux + uy * uy + tau * tau * ueta * ueta);
  auto out = match(one_cell(e, p, {ut, ux, uy, ueta}, tau), tau);
  EXPECT_NEAR(out.eps, e, kFloat * e);
  EXPECT_NEAR(out.u[0], ux, kFloat);
  EXPECT_NEAR(out.u[1], uy, kFloat);
  EXPECT_NEAR(out.u[2], ueta, kFloat / tau);
  EXPECT_NEAR(out.Tr, e - 3 * p, kFloat * e);
  for (double pi : {out.pitautau, out.pitaux, out.pitauy, out.pixx, out.pixy, out.piyy})
    EXPECT_NEAR(pi, 0.0, 10 * kFloat * e);
}

// A traceless shear tensor orthogonal to u = (1, 0, 0, 0) comes back component by component.
TEST(Landau, ShearStressAtRest) {
  const double tau = 0.4, e = 4.0, p = 1.2, a = 0.3, b = -0.1, c = 0.05;
  Mat4x4 pi{};
  pi[1][1] = a;
  pi[2][2] = b;
  pi[1][2] = pi[2][1] = c;
  pi[3][3] = -(a + b) / (tau * tau);
  auto out = match(one_cell(e, p, {1, 0, 0, 0}, tau, pi), tau);
  EXPECT_NEAR(out.eps, e, kFloat * e);
  EXPECT_NEAR(out.pixx, a, kFloat * e);
  EXPECT_NEAR(out.piyy, b, kFloat * e);
  EXPECT_NEAR(out.pixy, c, kFloat * e);
  EXPECT_NEAR(out.pietaeta, -(a + b) / (tau * tau), kFloat * e / (tau * tau));
  EXPECT_NEAR(out.Tr, e - 3 * p, kFloat * e);
}

TEST(Landau, EmptyCellIsZero) {
  auto out = match(one_cell(0, 0, {1, 0, 0, 0}, 0.4), 0.4);
  EXPECT_EQ(out.eps, 0.0);
  EXPECT_EQ(out.u[0], 0.0);
  EXPECT_EQ(out.Tr, 0.0);
  EXPECT_EQ(out.pixx, 0.0);
}

// One massive parton deposited on the grid is dust: in each cell the Landau energy density
// is K W m^2 / p^tau, the velocity is p / m, and there is no pressure or shear.
TEST(Landau, OnePartonIsDust) {
  Grid g;
  g.nx = g.ny = g.neta = 21;
  g.Lx = g.Ly = g.Leta = 4.0;
  const double m = 0.5;
  AMPTSmearer s = g.smearer();
  s.thermalized_partons = {PartonThermalized(2, m, g.tau0, Vec3({0, 0, 0}), Vec3({0, 0, 0}))};
  testing::internal::CaptureStdout();
  s.fill_Tmunu(g.sigma_r, g.sigma_eta);
  Hydrodynamizer h(s.Tmunu, g.tau0, g.nx, g.ny, g.neta, "hyperbolic");
  h.diagonalize();
  testing::internal::GetCapturedStdout();
  int cells = 0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const double T00 = s.Tmunu[ix][iy][ie][0][0];
        if (T00 < 1e-6) continue;
        const auto& out = h.TmunuOut[ix][iy][ie];
        const double ptau = m * std::cosh(g.eta(ie)), peta = -m * std::sinh(g.eta(ie)) / g.tau0;
        const double rho = T00 * m * m / (ptau * ptau);  // T^{tau tau} = rho (p^tau / m)^2
        EXPECT_NEAR(out.eps, rho, kFloat * T00);
        EXPECT_NEAR(out.Tr, rho, kFloat * T00);
        EXPECT_NEAR(out.u[2], peta / m, kFloat * (1 + std::fabs(peta / m)));
        EXPECT_NEAR(out.u[0], 0.0, kFloat);
        ++cells;
      }
  EXPECT_GT(cells, 0);
}

// The energy that global_conservation_law rebuilds from the Landau decomposition equals
// the energy of the deposited tensor.
TEST(Landau, EnergyFromTheDecompositionEqualsTheTensorEnergy) {
  Grid g;
  g.nx = g.ny = 31;
  g.neta = 31;
  g.Lx = g.Ly = g.Leta = 6.0;
  AMPTSmearer s = g.smearer();
  s.thermalized_partons = {
      PartonThermalized(2, 0.006, g.tau0, Vec3({0.2, 0.1, 0.0}), Vec3({0.6, 0.1, 0.4})),
      PartonThermalized(-1, 0.01, 0.5, Vec3({-0.3, 0.2, 0.3}), Vec3({-0.2, 0.5, 0.9})),
      PartonThermalized(21, 0.0, 0.45, Vec3({0.0, -0.4, -0.2}), Vec3({0.1, -0.7, -0.5})),
  };
  testing::internal::CaptureStdout();
  s.fill_Tmunu(g.sigma_r, g.sigma_eta);
  Hydrodynamizer h(s.Tmunu, g.tau0, g.nx, g.ny, g.neta, "hyperbolic");
  h.diagonalize();
  AMPTGenesis ag;
  ag.nx = g.nx;
  ag.ny = g.ny;
  ag.neta = g.neta;
  ag.Lx = g.Lx;
  ag.Ly = g.Ly;
  ag.Leta = g.Leta;
  ag.tau0 = g.tau0;
  ag.coordinate_system = "hyperbolic";
  const double E_landau = ag.global_conservation_law(h);
  testing::internal::GetCapturedStdout();
  const double E_tensor = ag_test::grid_energy(s, g);
  EXPECT_NEAR(E_landau, E_tensor, kFloat * E_tensor);
}

}  // namespace
