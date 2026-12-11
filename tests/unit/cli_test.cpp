// AMPT-Genesis.exe run as a user runs it: configuration file, output formats,
// errors, and the eccentricity-only modes. The input is the O+O event stored in
// tests/data/oo200_b2 (made with the public AMPT, see its README).
#include "ag_test_helpers.h"

namespace {

using Config = std::map<std::string, std::map<std::string, std::string>>;

const std::string kEvent = std::string(AG_SOURCE_DIR) + "/tests/data/oo200_b2";

/// A small grid on the stored event: 31 x 31 x 41 cells of 0.4 (fm, fm, 1), sigma = 0.8.
Config base_config(const std::string& dir) {
  return {
      {"npoints", {{"x", "31"}, {"y", "31"}, {"eta", "41"}}},
      {"side_size", {{"x", "12"}, {"y", "12"}, {"eta", "16"}}},
      {"paths", {{"input", kEvent}, {"output", dir + "/ic.dat"}}},
      {"smearing", {{"sigma_r", "0.8"}, {"sigma_eta", "0.8"}, {"K", "1.0"}, {"tau0", "0.4"}}},
      {"coordinates", {{"system", "hyperbolic"}}},
  };
}

struct Run {
  int status;
  std::string log;
  std::string dir;
};

Run run_genesis(const std::string& name, const Config& changes = {}, bool keep_dir = false,
                const std::string& dir_in = "") {
  std::string dir = keep_dir ? dir_in : ag_test::scratch(name);
  Config c = base_config(dir);
  for (const auto& [section, keys] : changes)
    for (const auto& [k, v] : keys) c[section][k] = v;
  ag_test::write_config(dir + "/genesis.cfg", c);
  Run r;
  r.dir = dir;
  r.status = ag_test::run("cd '" + dir + "' && '" AG_EXE "' genesis.cfg", &r.log);
  return r;
}

int count_line(const std::string& path, const std::string& prefix) {
  std::ifstream f(path);
  std::string line;
  while (std::getline(f, line))
    if (line.rfind(prefix, 0) == 0) return std::stoi(line.substr(line.rfind(':') + 1));
  return -1;
}

std::string slurp(const std::string& path) {
  std::ifstream f(path);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

TEST(Cli, StandardRunWritesTheLandauMatchedCells) {
  auto r = run_genesis("standard");
  ASSERT_EQ(r.status, 0) << r.log;
  auto rows = ag_test::read_rows(r.dir + "/ic.dat");
  ASSERT_GT(rows.size(), 0u);
  for (const auto& row : rows) ASSERT_EQ(row.size(), 17u);
  EXPECT_EQ(count_line(r.dir + "/ic.dat", "# cells_above_energy_density_cutoff"), static_cast<int>(rows.size()));
  EXPECT_NE(r.log.find("Actual total energy"), std::string::npos);
  for (const auto& row : rows) EXPECT_GT(row[3], 0.15);  // energy density above the cutoff
}

TEST(Cli, DiffusionCurrentsAddTwelveColumns) {
  auto r = run_genesis("diffusion", {{"output", {{"output_diffusion", "true"}}}});
  ASSERT_EQ(r.status, 0) << r.log;
  auto rows = ag_test::read_rows(r.dir + "/ic.dat");
  ASSERT_GT(rows.size(), 0u);
  for (const auto& row : rows) ASSERT_EQ(row.size(), 29u);
}

TEST(Cli, RawTensorOutput) {
  auto r = run_genesis("raw", {{"output", {{"raw_tmunu", "true"}}}});
  ASSERT_EQ(r.status, 0) << r.log;
  auto rows = ag_test::read_rows(r.dir + "/ic.dat");
  ASSERT_GT(rows.size(), 0u);
  for (const auto& row : rows) ASSERT_EQ(row.size(), 25u);
  EXPECT_NE(r.log.find("energy_density_cutoff defaulted to 1e-06"), std::string::npos) << r.log;
  EXPECT_NE(r.log.find("Actual total energy (from raw T^{mu nu})"), std::string::npos);
}

TEST(Cli, RawOutputIsDividedByTestParticles) {
  auto one = run_genesis("raw_ntest1", {{"output", {{"raw_tmunu", "true"}}}});
  auto two = run_genesis("raw_ntest2", {{"output", {{"raw_tmunu", "true"}}}, {"input", {{"test_particles", "2"}}}});
  ASSERT_EQ(one.status, 0) << one.log;
  ASSERT_EQ(two.status, 0) << two.log;
  auto a = ag_test::read_rows(one.dir + "/ic.dat"), b = ag_test::read_rows(two.dir + "/ic.dat");
  // the same cells pass the cutoff only if none sits between 1e-6 and 2e-6: compare matching rows
  size_t compared = 0;
  for (size_t i = 0, j = 0; i < a.size() && j < b.size();) {
    if (a[i][0] == b[j][0] && a[i][1] == b[j][1] && a[i][2] == b[j][2]) {
      if (a[i][3] > 1e-3) {
        EXPECT_NEAR(b[j][3], a[i][3] / 2, 1e-8 + 1e-7 * a[i][3]);
        ++compared;
      }
      ++i;
      ++j;
    } else {
      ++i;  // a has cells b dropped
    }
  }
  EXPECT_GT(compared, 0u);
}

TEST(Cli, SameInputTwiceGivesTheSameFile) {
  auto a = run_genesis("repeat_a"), b = run_genesis("repeat_b");
  ASSERT_EQ(a.status, 0);
  ASSERT_EQ(b.status, 0);
  EXPECT_EQ(slurp(a.dir + "/ic.dat"), slurp(b.dir + "/ic.dat"));
}

TEST(Cli, DebugRootOnlyWhenAsked) {
  auto off = run_genesis("debug_off");
  ASSERT_EQ(off.status, 0) << off.log;
  EXPECT_FALSE(std::filesystem::exists(off.dir + "/debug.root"));
  auto on = run_genesis("debug_on", {{"output", {{"debug_root", "true"}}}});
  ASSERT_EQ(on.status, 0) << on.log;
  EXPECT_TRUE(std::filesystem::exists(on.dir + "/debug.root"));
}

TEST(Cli, HelpListsTheOptions) {
  std::string out;
  EXPECT_EQ(ag_test::run("'" AG_EXE "' --help", &out), 0);
  for (const char* key : {"smearing.backpropagate", "smearing.milne_momentum", "smearing.eta_deposit_center",
                          "input.format", "output.raw_tmunu", "coordinates.system"})
    EXPECT_NE(out.find(key), std::string::npos) << key;
}

TEST(Cli, MissingConfigFileIsAnError) {
  std::string dir = ag_test::scratch("no_config"), out;
  int status = ag_test::run("cd '" + dir + "' && '" AG_EXE "' does_not_exist.cfg", &out);
  EXPECT_NE(status, 0);
  EXPECT_NE(out.find("Can not open config file"), std::string::npos) << out;
}

TEST(Cli, UnknownInputFormatIsAnError) {
  auto r = run_genesis("bad_format", {{"input", {{"format", "oscar1999"}}}});
  EXPECT_EQ(r.status, 1);
  EXPECT_NE(r.log.find("unknown input.format"), std::string::npos) << r.log;
}

TEST(Cli, UnknownCoordinateSystemIsAnError) {
  auto r = run_genesis("bad_coordinates", {{"coordinates", {{"system", "polar"}}}});
  EXPECT_EQ(r.status, 1);
  EXPECT_NE(r.log.find("Unknown coordinate system"), std::string::npos) << r.log;
}

// ---- SMASH input --------------------------------------------------------------

/// A SMASH_IC.oscar with a few hadrons formed before tau0 near the centre.
void write_smash(const std::string& dir) {
  std::ofstream f(dir + "/SMASH_IC.oscar");
  f << "#!OSCAR2013Extended SMASH_IC t x y z mass p0 px py pz pdg ID charge ncoll form_time xsecfac "
       "proc_id_origin proc_type_origin time_last_coll pdg_mother1 pdg_mother2 baryon_number strangeness\n";
  f << "# event 0 in 4\n";
  // t x y z mass p0 px py pz pdg ID charge ncoll form_time xsecfac proc_id proc_type t_last m1 m2 B S
  f << "0.3 0.0 0.0 0.0 0.938 0.950 0.1 0.1 0.0 2212 0 1 0 0.3 1 0 0 0.3 0 0 1 0\n";
  f << "0.3 0.4 0.0 0.05 0.138 0.200 0.1 -0.1 0.05 211 1 1 0 0.3 1 0 0 0.3 0 0 0 0\n";
  f << "0.3 -0.4 0.2 -0.05 1.116 1.130 -0.1 0.1 -0.1 3122 2 0 0 0.3 1 0 0 0.3 0 0 1 -1\n";
  f << "0.3 0.0 -0.4 0.0 0.494 0.520 0.0 0.1 0.1 321 3 1 0 0.3 1 0 0 0.3 0 0 0 1\n";
  f << "0.3 0.0 0.0 0.0 0.938 0.950 0.1 0.1\n";  // malformed: skipped
  f << "# event 0 end 0 impact   0.000 scattering_projectile_target yes\n";
}

TEST(Cli, SmashInputIsRead) {
  std::string dir = ag_test::scratch("smash");
  write_smash(dir);
  auto r = run_genesis("smash", {{"input", {{"format", "smash"}}}, {"paths", {{"input", dir}}}}, true, dir);
  ASSERT_EQ(r.status, 0) << r.log;
  EXPECT_NE(r.log.find("Read 4 SMASH IC particles"), std::string::npos) << r.log;
  EXPECT_NE(r.log.find("skipped 1 malformed lines"), std::string::npos) << r.log;
  EXPECT_GT(ag_test::read_rows(dir + "/ic.dat").size(), 0u);
}

// input.test_particles is documented as dividing T^{mu nu} and all currents, but only
// the raw_tmunu output divides by it: the standard (Landau-matched) output does not.
TEST(KnownIssue, TestParticlesAlsoScaleTheStandardOutput) {
  std::string d1 = ag_test::scratch("smash_ntest1"), d2 = ag_test::scratch("smash_ntest2");
  write_smash(d1);
  write_smash(d2);
  auto one = run_genesis("", {{"input", {{"format", "smash"}}}, {"paths", {{"input", d1}}}}, true, d1);
  auto two = run_genesis("", {{"input", {{"format", "smash"}, {"test_particles", "2"}}}, {"paths", {{"input", d2}}}},
                         true, d2);
  ASSERT_EQ(one.status, 0) << one.log;
  ASSERT_EQ(two.status, 0) << two.log;
  auto a = ag_test::read_rows(d1 + "/ic.dat"), b = ag_test::read_rows(d2 + "/ic.dat");
  ASSERT_GT(a.size(), 0u);
  double emax_a = 0, emax_b = 0;
  for (const auto& r : a) emax_a = std::max(emax_a, r[3]);
  for (const auto& r : b) emax_b = std::max(emax_b, r[3]);
  EXPECT_NEAR(emax_b, emax_a / 2, 1e-6 * emax_a);
}

// ---- options that are not checked -------------------------------------------------

// A misspelt value of smearing.eta_deposit_center or smearing.milne_momentum is taken
// silently as the other setting ("eta_s" and "parton"), instead of being refused.
TEST(KnownIssue, UnknownEtaDepositCenterIsRefused) {
  auto r = run_genesis("bad_centre", {{"smearing", {{"eta_deposit_center", "rapidty"}}}});
  EXPECT_NE(r.status, 0) << r.log;
}

TEST(KnownIssue, UnknownMilneMomentumIsRefused) {
  auto r = run_genesis("bad_milne", {{"smearing", {{"milne_momentum", "gird"}}}});
  EXPECT_NE(r.status, 0) << r.log;
}

// ---- eccentricity-only modes --------------------------------------------------------

// The three eccentricity modes build their own smearer and never pass it
// smearing.backpropagate (and run_ecc_analytic not milne_momentum or
// eta_deposit_center either): with 36 partons of this event formed after tau0, the
// eccentricities should change when back-propagation is turned on.
std::string ecc_file(const std::string& name, const Config& mode) {
  auto r = run_genesis(name, mode);
  EXPECT_EQ(r.status, 0) << r.log;
  return slurp(r.dir + "/ecc_scan.txt");
}

Config with_backprop(Config c, bool on) {
  c["smearing"]["backpropagate"] = on ? "true" : "false";
  return c;
}

TEST(Cli, EccentricityScanWritesOneLinePerSigma) {
  auto r = run_genesis("ecc_scan", {{"output", {{"sigma_scan", "0.6,0.8,1.0"}}}});
  ASSERT_EQ(r.status, 0) << r.log;
  auto rows = ag_test::read_rows(r.dir + "/ecc_scan.txt");
  ASSERT_EQ(rows.size(), 3u);
  for (const auto& row : rows) EXPECT_EQ(row.size(), 9u);
  EXPECT_DOUBLE_EQ(rows[0][0], 0.6);
}

TEST(KnownIssue, EccentricityScanHonoursBackpropagate) {
  Config mode = {{"output", {{"sigma_scan", "0.8"}}}};
  EXPECT_NE(ecc_file("ecc_bp_off", with_backprop(mode, false)), ecc_file("ecc_bp_on", with_backprop(mode, true)));
}

TEST(KnownIssue, AnalyticEccentricityHonoursBackpropagate) {
  Config mode = {{"output", {{"sigma_scan", "0.8"}, {"ecc_analytic", "true"}}}};
  EXPECT_NE(ecc_file("ana_bp_off", with_backprop(mode, false)), ecc_file("ana_bp_on", with_backprop(mode, true)));
}

TEST(KnownIssue, MomentumAnisotropyHonoursBackpropagate) {
  Config mode = {{"output", {{"ecc_momentum", "true"}}}};
  EXPECT_NE(ecc_file("mom_bp_off", with_backprop(mode, false)), ecc_file("mom_bp_on", with_backprop(mode, true)));
}

// The eccentricity modes always call parse_history(): with input.format = smash they
// look for AMPT files that are not there.
TEST(KnownIssue, EccentricityScanReadsSmashInput) {
  std::string dir = ag_test::scratch("ecc_smash");
  write_smash(dir);
  auto r = run_genesis("", {{"input", {{"format", "smash"}}}, {"paths", {{"input", dir}}},
                            {"output", {{"sigma_scan", "0.8"}}}},
                       true, dir);
  EXPECT_EQ(r.status, 0) << r.log;
  EXPECT_EQ(ag_test::read_rows(dir + "/ecc_scan.txt").size(), 1u);
}

}  // namespace
