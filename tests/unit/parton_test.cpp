// PartonCollision and PartonThermalized: proper time, space-time rapidity and the
// Milne components of the momentum.
#include "ag_test_helpers.h"

namespace {

constexpr double kRoundOff = 1e-12;

TEST(PartonCollision, ProperTimeAndSpaceTimeRapidity) {
  PartonCollision p(2, 0.006, 2.0, Vec3({0.3, -0.1, 1.0}), Vec3({0, 0, 0}), Vec3({0.5, 0.2, 0.1}));
  EXPECT_NEAR(p.tau, std::sqrt(3.0), kRoundOff);
  EXPECT_NEAR(p.eta_s, 0.5 * std::log(3.0), kRoundOff);
  EXPECT_EQ(p.pid, 2);
  EXPECT_DOUBLE_EQ(p.t, 2.0);  // the time offset T0 is zero
}

TEST(PartonCollision, AtZEqualZeroTheRapidityIsZero) {
  PartonCollision p(21, 0.0, 0.7, Vec3({1.0, 2.0, 0.0}), Vec3({0, 0, 0}), Vec3({0, 0, 1}));
  EXPECT_DOUBLE_EQ(p.eta_s, 0.0);
  EXPECT_DOUBLE_EQ(p.tau, 0.7);
}

TEST(PartonThermalized, EnergyTransverseMassAndRapidity) {
  const double m = 0.3, px = 0.4, py = -0.5, pz = 2.0;
  PartonThermalized p(1, m, 1.0, Vec3({0, 0, 0.2}), Vec3({px, py, pz}));
  const double E = std::sqrt(m * m + px * px + py * py + pz * pz);
  EXPECT_NEAR(p.E, E, kRoundOff);
  EXPECT_NEAR(p.mT, std::sqrt(m * m + px * px + py * py), kRoundOff);
  EXPECT_NEAR(p.Y, 0.5 * std::log((E + pz) / (E - pz)), kRoundOff);
}

// p^tau and p^eta are the Milne components of the same four-momentum: they give
// back E and p_z, and the mass shell, at the parton's own (tau, eta_s).
TEST(PartonThermalized, MilneMomentumIsTheSameFourVector) {
  const double m = 0.3, px = 0.4, py = -0.5, pz = 2.0, t = 1.3, z = 0.4;
  PartonThermalized p(3, m, t, Vec3({0.1, 0.2, z}), Vec3({px, py, pz}));
  const double ch = std::cosh(p.eta_s), sh = std::sinh(p.eta_s);
  EXPECT_NEAR(p.ptau * ch + p.tau * p.peta * sh, p.E, kRoundOff);
  EXPECT_NEAR(p.ptau * sh + p.tau * p.peta * ch, pz, kRoundOff);
  EXPECT_NEAR(p.ptau * p.ptau - p.tau * p.tau * p.peta * p.peta, p.mT * p.mT, kRoundOff);
}

TEST(PartonThermalized, MovingWithItsOwnRapidityHasNoPEta) {
  // z/t = p_z/E: the parton sits at eta_s = Y, so p^eta = 0 and p^tau = m_T.
  const double m = 0.2, pz = 1.5, E = std::sqrt(m * m + pz * pz), t = 2.0;
  PartonThermalized p(21, m, t, Vec3({0, 0, t * pz / E}), Vec3({0, 0, pz}));
  EXPECT_NEAR(p.eta_s, p.Y, kRoundOff);
  EXPECT_NEAR(p.peta, 0.0, kRoundOff);
  EXPECT_NEAR(p.ptau, p.mT, kRoundOff);
}

}  // namespace
