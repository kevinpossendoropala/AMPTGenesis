// Reading AMPT's parton files (AMPTSmearer::parse_history) and free-streaming the
// partons to the tau0 surface (AMPTSmearer::propagate), on a tiny synthetic event.
#include "ag_test_helpers.h"

namespace {

using ag_test::Collision;
using ag_test::Grid;
using ag_test::Record;

constexpr double kRoundOff = 1e-12;

// Five partons, tau0 = 0.4:
//   1 gluon formed at t = 0.1, no collision                    -> kept, initial record
//   2 d formed at t = 1.0 (z = 0, so tau = 1 > tau0)            -> dropped, or back-propagated
//   3 u formed at 0.1, collides at 0.2 (with 4) and 0.6 (with 5) -> record of the 0.2 collision
//   4 s formed at 0.05, collides at 0.2 only                    -> its last record (the 0.2 collision)
//   5 gluon formed at 0.5, collides at 0.6                     -> dropped, or back-propagated
const std::vector<Record> kInitial = {
    {21, 0.3, 0.1, 1.2, 0.0, 0.5, -0.3, 0.02, 0.1},  {1, 0.2, 0.2, 0.3, 0.01, -0.4, 0.4, 0.0, 1.0},
    {2, 0.5, 0.0, 0.2, 0.006, 0.0, 0.0, 0.0, 0.1},   {3, -0.5, 0.0, 0.1, 0.2, 0.1, 0.0, 0.0, 0.05},
    {21, 0.0, 0.4, -0.3, 0.0, 0.0, -0.2, 0.0, 0.5},
};
const Record kOut1u{2, 0.1, 0.3, 0.25, 0.006, 0.05, 0.0, 0.0, 0.2};
const Record kOut1s{3, -0.1, -0.3, 0.05, 0.2, 0.08, 0.0, 0.0, 0.2};
const Record kOut2u{2, 0.05, 0.5, 0.0, 0.006, 0.1, 0.1, 0.0, 0.6};
const Record kOut2g{21, 0.05, 0.2, -0.05, 0.0, 0.1, 0.0, 0.0, 0.6};
const std::vector<Collision> kCollisions = {
    {3, 4, kInitial[2], kInitial[3], kOut1u, kOut1s},
    {3, 5, kOut1u, kInitial[4], kOut2u, kOut2g},
};

std::string write_event(const std::string& name) {
  std::string dir = ag_test::scratch(name);
  ag_test::write_ampt_event(dir, kInitial, kCollisions, 2.5, 3, 4);
  return dir;
}

double energy(const Record& r) { return std::sqrt(r.m * r.m + r.px * r.px + r.py * r.py + r.pz * r.pz); }

// The parton that free_streamer would produce from record r: on the straight line
// x(t) = x_r + v (t - t_r), at the time where it crosses tau0 (hyperbolic) or t = tau0.
void expect_on_straight_line(const PartonThermalized& p, const Record& r) {
  const double E = energy(r);
  const double dt = p.t - r.t;
  EXPECT_NEAR(p.x[0], r.x + r.px / E * dt, kRoundOff);
  EXPECT_NEAR(p.x[1], r.y + r.py / E * dt, kRoundOff);
  EXPECT_NEAR(p.x[2], r.z + r.pz / E * dt, kRoundOff);
  EXPECT_DOUBLE_EQ(p.outgoing_mom[0], r.px);
  EXPECT_DOUBLE_EQ(p.outgoing_mom[1], r.py);
  EXPECT_DOUBLE_EQ(p.outgoing_mom[2], r.pz);
  EXPECT_EQ(p.pid, r.pid);
}

TEST(ParseHistory, ReadsTheEventHeader) {
  Grid g;
  auto s = g.smearer(write_event("header"));
  s.parse_history();
  EXPECT_DOUBLE_EQ(s.impact_parameter, 2.5);
  EXPECT_DOUBLE_EQ(s.NpartProj, 3);
  EXPECT_DOUBLE_EQ(s.NpartTarg, 4);
  EXPECT_DOUBLE_EQ(s.Npart, 7);
}

TEST(ParseHistory, TotalFourMomentumIsThatOfTheInitialPartons) {
  Grid g;
  auto s = g.smearer(write_event("net_p"));
  s.parse_history();
  double E = 0, px = 0, py = 0, pz = 0;
  for (const auto& r : kInitial) {
    E += energy(r);
    px += r.px;
    py += r.py;
    pz += r.pz;
  }
  EXPECT_NEAR(s.net_p[0], E, kRoundOff);
  EXPECT_NEAR(s.net_p[1], px, kRoundOff);
  EXPECT_NEAR(s.net_p[2], py, kRoundOff);
  EXPECT_NEAR(s.net_p[3], pz, kRoundOff);
}

TEST(Propagate, KeepsThePartonsFormedBeforeTau0WithTheRightRecord) {
  Grid g;
  auto s = g.smearer(write_event("select"));
  s.parse_history();
  s.propagate(g.tau0);
  ASSERT_EQ(s.thermalized_partons.size(), 3u);
  expect_on_straight_line(s.thermalized_partons[0], kInitial[0]);  // no collision
  expect_on_straight_line(s.thermalized_partons[1], kOut1u);       // the record before the crossing
  expect_on_straight_line(s.thermalized_partons[2], kOut1s);       // all collisions before tau0
}

TEST(Propagate, HyperbolicPartonsLandOnTheTau0Surface) {
  Grid g;
  auto s = g.smearer(write_event("on_tau0"));
  s.parse_history();
  s.propagate(g.tau0);
  for (const auto& p : s.thermalized_partons) {
    EXPECT_NEAR(p.tau, g.tau0, kRoundOff);
    EXPECT_NEAR(std::sqrt(p.t * p.t - p.x[2] * p.x[2]), g.tau0, kRoundOff);
  }
}

TEST(Propagate, CartesianPartonsLandOnTEqualTau0) {
  Grid g;
  g.coordinates = "cartesian";
  auto s = g.smearer(write_event("cartesian"));
  s.parse_history();
  s.propagate(g.tau0);
  ASSERT_EQ(s.thermalized_partons.size(), 3u);
  for (const auto& p : s.thermalized_partons) EXPECT_DOUBLE_EQ(p.t, g.tau0);
  expect_on_straight_line(s.thermalized_partons[0], kInitial[0]);
}

TEST(Propagate, BackPropagationKeepsEveryPartonOnTau0) {
  Grid g;
  auto s = g.smearer(write_event("backprop"));
  s.parse_history();
  s.backpropagate = true;
  s.propagate(g.tau0);
  ASSERT_EQ(s.thermalized_partons.size(), 5u);
  // Order follows the partons: 1, 2 (late), 3, 4, 5 (late).
  expect_on_straight_line(s.thermalized_partons[1], kInitial[1]);
  expect_on_straight_line(s.thermalized_partons[4], kInitial[4]);
  EXPECT_LT(s.thermalized_partons[1].t, kInitial[1].t);  // streamed backward
  EXPECT_LT(s.thermalized_partons[4].t, kInitial[4].t);
  for (const auto& p : s.thermalized_partons) EXPECT_NEAR(p.tau, g.tau0, kRoundOff);
}

// The counters printed by propagate() ("with 0 collisions accepted" and "with
// collisions accepted") should add up to the number of partons kept. A parton whose
// collisions all happen before tau0 is kept through a third branch that increments
// neither counter, so the printed numbers miss it (parton 4 here).
TEST(KnownIssue, AcceptedPartonCountersAddUpToThePartonsKept) {
  Grid g;
  auto s = g.smearer(write_event("counters"));
  s.parse_history();
  testing::internal::CaptureStdout();
  s.propagate(g.tau0);
  std::string out = testing::internal::GetCapturedStdout();
  auto number_after = [&](const std::string& key) {
    auto pos = out.find(key);
    return pos == std::string::npos ? -1 : std::stoi(out.substr(pos + key.size()));
  };
  int no_collision = number_after("Number of partons with 0 collisions accepted: ");
  int with_collisions = number_after("Number of partons with collisions accepted: ");
  ASSERT_GE(no_collision, 0);
  ASSERT_GE(with_collisions, 0);
  EXPECT_EQ(no_collision + with_collisions, static_cast<int>(s.thermalized_partons.size()));
}

// A clean stop with an error code. ROOT's signal handler turns a crash into an exit
// with code 128 + signal after printing a stack trace, so codes from 128 up are crashes.
bool exited_with_error(int status) {
  return WIFEXITED(status) && WEXITSTATUS(status) != 0 && WEXITSTATUS(status) < 128;
}

// parse_history() indexes the first line of parton-collisionsHistory.dat and of
// ampt.dat without checking that the files exist: a missing file is undefined
// behaviour (a crash) instead of an error message.
TEST(KnownIssue, MissingCollisionHistoryStopsWithAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::string dir = write_event("no_history");
  std::filesystem::remove(dir + "/parton-collisionsHistory.dat");
  Grid g;
  EXPECT_EXIT(
      {
        auto s = g.smearer(dir);
        s.parse_history();
        std::exit(0);
      },
      exited_with_error, "");
}

TEST(KnownIssue, MissingAmptDatStopsWithAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::string dir = write_event("no_ampt_dat");
  std::filesystem::remove(dir + "/ampt.dat");
  Grid g;
  EXPECT_EXIT(
      {
        auto s = g.smearer(dir);
        s.parse_history();
        std::exit(0);
      },
      exited_with_error, "");
}

TEST(ParseHistory, ShortInitialFileStopsWithAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::string dir = ag_test::scratch("short_initial");
  ag_test::write_ampt_event(dir, kInitial, kCollisions);
  // claim one more parton than the file holds
  {
    std::ofstream f(dir + "/parton-collisionsHistory.dat");
    f << "           1         6\n";
  }
  Grid g;
  EXPECT_EXIT(
      {
        auto s = g.smearer(dir);
        s.parse_history();
        std::exit(0);
      },
      testing::ExitedWithCode(1), "shorter than npartons");
}

}  // namespace
