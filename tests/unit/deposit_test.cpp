// Depositing partons on the grid (AMPTSmearer::fill_Tmunu): the kernel, the
// energy-momentum tensor of a parton, the conserved charges of each flavour,
// and where in eta the deposit is centred.
#include "ag_test_helpers.h"

namespace {

using ag_test::Grid;
using ag_test::kernel_1d;
using ag_test::kernel_2d;

constexpr double kRoundOff = 1e-12;

/// A parton on the tau0 surface at (x, y, eta_s) with momentum (px, py) and rapidity Y.
PartonThermalized on_tau0(int pid, double m, double tau0, double x, double y, double eta_s, double px,
                          double py, double Y) {
  const double mT = std::sqrt(m * m + px * px + py * py);
  return PartonThermalized(pid, m, tau0 * std::cosh(eta_s), Vec3({x, y, tau0 * std::sinh(eta_s)}),
                           Vec3({px, py, mT * std::sinh(Y)}));
}

/// The kernel value at a grid cell for a deposit centred at (x0, y0, eta0), as fill_Tmunu
/// applies it in hyperbolic coordinates (the 1/tau0 is the Jacobian).
double kernel_at(const Grid& g, int ix, int iy, int ie, double x0, double y0, double eta0) {
  const double r = std::hypot(g.x(ix) - x0, g.y(iy) - y0);
  const double w = kernel_2d(r, g.sigma_r) * kernel_1d(g.eta(ie) - eta0, g.sigma_eta);
  return g.coordinates == "hyperbolic" ? w / g.tau0 : w;
}

double max_abs(const boost::multi_array<double, 3>& a) {
  double m = 0;
  for (auto it = a.data(); it != a.data() + a.num_elements(); ++it) m = std::max(m, std::fabs(*it));
  return m;
}

AMPTSmearer deposit(const Grid& g, const std::vector<PartonThermalized>& partons,
                    const std::string& milne = "grid", const std::string& centre = "eta_s") {
  AMPTSmearer s = g.smearer();
  s.thermalized_partons = partons;
  s.milne_momentum = milne;
  s.eta_deposit_center = centre;
  testing::internal::CaptureStdout();  // fill_Tmunu prints flavour counts
  s.fill_Tmunu(g.sigma_r, g.sigma_eta);
  testing::internal::GetCapturedStdout();
  return s;
}

// ---- the kernel ---------------------------------------------------------------

TEST(Deposit, OnePartonGivesTheKernelTimesItsCharge) {
  Grid g;
  auto p = on_tau0(2, 0.006, g.tau0, 0.13, -0.27, 0.31, 0.4, -0.2, 0.8);
  auto s = deposit(g, {p});
  const double B = 1.0 / 3.0, scale = max_abs(s.j0);
  ASSERT_GT(scale, 0.0);
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie)
        ASSERT_NEAR(s.j0[ix][iy][ie], B * kernel_at(g, ix, iy, ie, p.x[0], p.x[1], p.eta_s), kRoundOff * scale)
            << "cell " << ix << " " << iy << " " << ie;
}

// The 1D cubic B-spline sums to exactly one on any grid whose spacing divides sigma_eta
// (here sigma_eta / deta = 3), wherever the parton sits.
TEST(Deposit, LongitudinalKernelSumsToOneOnEveryColumn) {
  Grid g;
  auto p = on_tau0(1, 0.01, g.tau0, 0.05, 0.11, 0.317, 0.3, 0.1, -0.4);
  auto s = deposit(g, {p});
  int columns = 0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy) {
      const double w2 = kernel_2d(std::hypot(g.x(ix) - p.x[0], g.y(iy) - p.x[1]), g.sigma_r);
      if (w2 <= 0) continue;
      double sum = 0;
      for (int ie = 0; ie < g.neta; ++ie) sum += s.j0[ix][iy][ie] * g.tau0 * g.deta();
      EXPECT_NEAR(sum / (w2 / 3.0), 1.0, kRoundOff) << "column " << ix << " " << iy;
      ++columns;
    }
  EXPECT_GT(columns, 0);
}

// The 2D radial kernel has no such identity: its grid sum is measured, not asserted.
TEST(Deposit, TransverseKernelSumIsMeasured) {
  Grid g;
  double sum = 0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy) sum += kernel_2d(std::hypot(g.x(ix) - 0.07, g.y(iy) + 0.03), g.sigma_r);
  sum *= g.dx() * g.dy();
  RecordProperty("transverse_sum", std::to_string(sum));
  EXPECT_GT(sum, 0.0);
}

TEST(Deposit, KernelIsSymmetricAroundAPartonOnAGridNode) {
  Grid g;
  auto s = deposit(g, {on_tau0(2, 0.3, g.tau0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)});
  const double scale = max_abs(s.j0);
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const double v = s.j0[ix][iy][ie];
        EXPECT_NEAR(v, s.j0[g.nx - 1 - ix][iy][ie], kRoundOff * scale);
        EXPECT_NEAR(v, s.j0[ix][g.ny - 1 - iy][ie], kRoundOff * scale);
        EXPECT_NEAR(v, s.j0[iy][ix][ie], kRoundOff * scale);
        EXPECT_NEAR(v, s.j0[ix][iy][g.neta - 1 - ie], kRoundOff * scale);
      }
}

// ---- the energy-momentum tensor -----------------------------------------------

// milne_momentum = grid: at each grid eta, p^tau = mT cosh(Y - eta) and
// p^eta = mT sinh(Y - eta) / tau, and T^{mu nu} = K p^mu p^nu / p^tau x kernel.
TEST(Deposit, TmunuIsTheMomentumOuterProductTimesTheKernel) {
  Grid g;
  auto p = on_tau0(21, 0.0, g.tau0, -0.2, 0.1, -0.15, 0.7, 0.3, 0.9);
  auto s = deposit(g, {p});
  double scale = 0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) scale = std::max(scale, std::fabs(s.Tmunu[ix][iy][ie][0][0]));
  ASSERT_GT(scale, 0.0);
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const double dY = p.Y - g.eta(ie);
        const std::array<double, 4> mom = {p.mT * std::cosh(dY), p.outgoing_mom[0], p.outgoing_mom[1],
                                           p.mT * std::sinh(dY) / p.tau};
        const double w = g.K * kernel_at(g, ix, iy, ie, p.x[0], p.x[1], p.eta_s);
        for (int mu = 0; mu < 4; ++mu)
          for (int nu = 0; nu < 4; ++nu)
            ASSERT_NEAR(s.Tmunu[ix][iy][ie][mu][nu], w * mom[mu] * mom[nu] / mom[0], kRoundOff * scale)
                << "cell " << ix << " " << iy << " " << ie << " component " << mu << nu;
      }
}

TEST(Deposit, TraceIsTheMassTerm) {
  Grid g;
  auto p = on_tau0(3, 0.25, g.tau0, 0.1, 0.1, 0.2, 0.3, -0.6, -0.5);
  auto s = deposit(g, {p});
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const auto& T = s.Tmunu[ix][iy][ie];
        const double trace = T[0][0] - T[1][1] - T[2][2] - g.tau0 * g.tau0 * T[3][3];
        const double ptau = p.mT * std::cosh(p.Y - g.eta(ie));
        const double w = g.K * kernel_at(g, ix, iy, ie, p.x[0], p.x[1], p.eta_s);
        ASSERT_NEAR(trace, w * p.mass * p.mass / ptau, kRoundOff * (std::fabs(T[0][0]) + 1e-300));
      }
}

TEST(Deposit, MasslessPartonIsTraceless) {
  Grid g;
  auto s = deposit(g, {on_tau0(21, 0.0, g.tau0, 0.0, 0.3, 0.4, 1.1, 0.2, 1.5)});
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const auto& T = s.Tmunu[ix][iy][ie];
        ASSERT_NEAR(T[0][0] - T[1][1] - T[2][2] - g.tau0 * g.tau0 * T[3][3], 0.0, kRoundOff * (T[0][0] + 1e-300));
      }
}

// With grid momenta, T^{tau tau} cosh(eta) + tau T^{tau eta} sinh(eta) = mT cosh(Y) = E at
// every cell, so the grid energy over K E equals the grid charge over the charge.
TEST(Deposit, EnergyAndChargeAreDepositedWithTheSameWeight) {
  Grid g;
  auto p = on_tau0(-2, 0.006, g.tau0, 0.21, -0.33, 0.45, 0.8, -0.1, 1.3);
  auto s = deposit(g, {p});
  const double w_energy = ag_test::grid_energy(s, g) / (g.K * p.E);
  const double w_charge = ag_test::grid_charge(s.j0, g) / (-1.0 / 3.0);
  EXPECT_NEAR(w_energy, w_charge, kRoundOff);
  RecordProperty("deposited_fraction", std::to_string(w_energy));
}

TEST(Deposit, LegacyPartonMomentumUsesTheMomentumAtEtaS) {
  Grid g;
  auto p = on_tau0(21, 0.0, g.tau0, 0.0, 0.0, 0.2, 0.5, 0.0, 0.7);
  auto s = deposit(g, {p}, "parton");
  const std::array<double, 4> mom = {p.ptau, p.outgoing_mom[0], p.outgoing_mom[1], p.peta};
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const double w = g.K * kernel_at(g, ix, iy, ie, p.x[0], p.x[1], p.eta_s);
        for (int mu = 0; mu < 4; ++mu)
          ASSERT_NEAR(s.Tmunu[ix][iy][ie][0][mu], w * mom[mu], kRoundOff * (std::fabs(w * mom[0]) + 1e-300));
      }
}

TEST(Deposit, CartesianHasNoJacobian) {
  Grid g;
  g.coordinates = "cartesian";
  PartonThermalized p(2, 0.006, g.tau0, Vec3({0.1, -0.1, 0.3}), Vec3({0.4, 0.2, 0.6}));
  auto s = deposit(g, {p});
  const std::array<double, 4> mom = {p.E, p.outgoing_mom[0], p.outgoing_mom[1], p.outgoing_mom[2]};
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) {
        const double w = kernel_at(g, ix, iy, ie, p.x[0], p.x[1], p.x[2]);  // centred at z
        for (int mu = 0; mu < 4; ++mu)
          ASSERT_NEAR(s.Tmunu[ix][iy][ie][0][mu], g.K * w * mom[mu], kRoundOff * (g.K * w * p.E + 1e-300));
        ASSERT_NEAR(s.j0[ix][iy][ie], w / 3.0, kRoundOff * (w + 1e-300));
      }
}

// A boost by k grid spacings in rapidity moves the whole deposit by k cells: the Milne
// components are boost invariant.
TEST(Deposit, RapidityShiftShiftsTheProfileByWholeCells) {
  Grid g;
  const int k = 5;
  const double shift = k * g.deta();
  auto a = deposit(g, {on_tau0(2, 0.006, g.tau0, 0.13, -0.2, 0.1, 0.4, 0.3, 0.6)});
  auto b = deposit(g, {on_tau0(2, 0.006, g.tau0, 0.13, -0.2, 0.1 + shift, 0.4, 0.3, 0.6 + shift)});
  double scale = 0;
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie < g.neta; ++ie) scale = std::max(scale, a.Tmunu[ix][iy][ie][0][0]);
  for (int ix = 0; ix < g.nx; ++ix)
    for (int iy = 0; iy < g.ny; ++iy)
      for (int ie = 0; ie + k < g.neta; ++ie) {
        for (int mu = 0; mu < 4; ++mu)
          for (int nu = 0; nu < 4; ++nu)
            ASSERT_NEAR(b.Tmunu[ix][iy][ie + k][mu][nu], a.Tmunu[ix][iy][ie][mu][nu], 1e-10 * scale);
        ASSERT_NEAR(b.j0[ix][iy][ie + k], a.j0[ix][iy][ie], 1e-10 * max_abs(a.j0));
        ASSERT_NEAR(b.j3[ix][iy][ie + k], a.j3[ix][iy][ie], 1e-10 * max_abs(a.j3) + 1e-300);
      }
}

// ---- where the deposit is centred in eta ----------------------------------------

TEST(Deposit, RapidityChargeCentresOnlyTheChargesAtY) {
  Grid g;
  auto p = on_tau0(2, 0.006, g.tau0, 0.0, 0.0, 0.2, 0.3, 0.0, 1.0);
  auto s = deposit(g, {p}, "grid", "rapidity_charge");
  const int ic = g.nx / 2;
  for (int ie = 0; ie < g.neta; ++ie) {
    const double wq = kernel_at(g, ic, ic, ie, 0.0, 0.0, p.Y);
    const double we = kernel_at(g, ic, ic, ie, 0.0, 0.0, p.eta_s);
    EXPECT_NEAR(s.j0[ic][ic][ie], wq / 3.0, kRoundOff * (wq + 1e-300));
    EXPECT_NEAR(s.Tmunu[ic][ic][ie][0][0], g.K * we * p.mT * std::cosh(p.Y - g.eta(ie)),
                kRoundOff * (g.K * we * p.E + 1e-300));
  }
}

TEST(Deposit, RapidityCentresEverythingAtY) {
  Grid g;
  auto p = on_tau0(2, 0.006, g.tau0, 0.0, 0.0, 0.2, 0.3, 0.0, 1.0);
  auto s = deposit(g, {p}, "grid", "rapidity");
  const int ic = g.nx / 2;
  for (int ie = 0; ie < g.neta; ++ie) {
    const double w = kernel_at(g, ic, ic, ie, 0.0, 0.0, p.Y);
    EXPECT_NEAR(s.j0[ic][ic][ie], w / 3.0, kRoundOff * (w + 1e-300));
    EXPECT_NEAR(s.Tmunu[ic][ic][ie][0][0], g.K * w * p.mT * std::cosh(p.Y - g.eta(ie)),
                kRoundOff * (g.K * w * p.E + 1e-300));
  }
}

// ---- conserved charges --------------------------------------------------------

struct Flavour {
  int pid;
  double B, Q, S;
};

class FlavourCharges : public testing::TestWithParam<Flavour> {};

// The charges on the grid divided by the deposited fraction of the energy give back the
// parton's (B, Q, S).
TEST_P(FlavourCharges, ChargesOnTheGridAreThoseOfTheFlavour) {
  const Flavour f = GetParam();
  Grid g;
  auto p = on_tau0(f.pid, 0.1, g.tau0, 0.1, 0.2, 0.1, 0.3, 0.2, 0.4);
  auto s = deposit(g, {p});
  const double w = ag_test::grid_energy(s, g) / (g.K * p.E);
  EXPECT_NEAR(ag_test::grid_charge(s.j0, g) / w, f.B, kRoundOff);
  EXPECT_NEAR(ag_test::grid_charge(s.j0e, g) / w, f.Q, kRoundOff);
  EXPECT_NEAR(ag_test::grid_charge(s.j0s, g) / w, f.S, kRoundOff);
}

INSTANTIATE_TEST_SUITE_P(
    Deposit, FlavourCharges,
    testing::Values(Flavour{1, 1. / 3, -1. / 3, 0}, Flavour{-1, -1. / 3, 1. / 3, 0}, Flavour{2, 1. / 3, 2. / 3, 0},
                    Flavour{-2, -1. / 3, -2. / 3, 0}, Flavour{3, 1. / 3, -1. / 3, -1}, Flavour{-3, -1. / 3, 1. / 3, 1},
                    Flavour{4, 1. / 3, 2. / 3, 0}, Flavour{-4, -1. / 3, -2. / 3, 0}, Flavour{5, 1. / 3, -1. / 3, 0},
                    Flavour{-5, -1. / 3, 1. / 3, 0}, Flavour{21, 0, 0, 0}),
    [](const testing::TestParamInfo<Flavour>& info) {
      return (info.param.pid < 0 ? "anti" : "") + std::to_string(std::abs(info.param.pid));
    });

TEST(Deposit, StoredChargesOfSmashHadronsAreUsed) {
  Grid g;
  auto p = on_tau0(3122, 1.116, g.tau0, 0.0, 0.1, 0.0, 0.2, 0.1, 0.3);  // a Lambda
  p.use_stored_charges = true;
  p.bcharge = 1;
  p.echarge = 0;
  p.scharge = -1;
  auto s = deposit(g, {p});
  const double w = ag_test::grid_energy(s, g) / (g.K * p.E);
  EXPECT_NEAR(ag_test::grid_charge(s.j0, g) / w, 1.0, kRoundOff);
  EXPECT_NEAR(ag_test::grid_charge(s.j0e, g) / w, 0.0, kRoundOff);
  EXPECT_NEAR(ag_test::grid_charge(s.j0s, g) / w, -1.0, kRoundOff);
}

// fill_Tmunu looks the PDG code up in ROOT's table and dereferences the result
// without a check: a code ROOT does not know (here 9999999) crashes the program
// instead of being reported.
TEST(KnownIssue, UnknownPdgCodeDoesNotCrash) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  Grid g;
  auto p = on_tau0(9999999, 0.5, g.tau0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0);
  EXPECT_EXIT(
      {
        deposit(g, {p});
        std::exit(0);
      },
      // ROOT's signal handler turns a crash into an exit with code 128 + signal
      [](int status) { return WIFEXITED(status) && WEXITSTATUS(status) < 128; }, "");
}

}  // namespace
