#include "hnf_at.hpp"
#include "skyscraper_core.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

using hnf::Degree;

namespace {
void check(bool value, const char* message) {
  if (!value) throw std::runtime_error(message);
}

template <class Exception, class Function>
void expect_throw(Function function, const char* message) {
  try {
    function();
  } catch (const Exception&) {
    return;
  }
  throw std::runtime_error(message);
}

hnf::Presentation interval(std::size_t rank = 1) {
  graded_linalg::array<int> columns(rank);
  for (std::size_t i = 0; i < rank; ++i) columns[i] = {static_cast<int>(i)};
  return hnf::Presentation(static_cast<int>(rank), static_cast<int>(rank), columns,
                           std::vector<Degree>(rank, Degree{1, 1}), std::vector<Degree>(rank, Degree{0, 0}));
}

// Direct sum of intervals generated at (0, 0); summand i dies at (1, relation_ys[i]).
hnf::Presentation intervals(const std::vector<double>& relation_ys) {
  graded_linalg::array<int> columns(relation_ys.size());
  std::vector<Degree> relations;
  for (std::size_t i = 0; i < relation_ys.size(); ++i) {
    columns[i] = {static_cast<int>(i)};
    relations.push_back({1, relation_ys[i]});
  }
  const int rank = static_cast<int>(relation_ys.size());
  return hnf::Presentation(rank, rank, columns, relations, std::vector<Degree>(relation_ys.size(), Degree{0, 0}));
}

hnf::Presentation zero_rank() {
  return hnf::Presentation(0, 0, graded_linalg::array<int>{}, std::vector<Degree>{}, std::vector<Degree>{});
}

std::vector<int> ranks(const std::vector<hnf::HN_factors>& hn) {
  std::vector<int> result;
  for (const auto& group : hn) {
    for (const auto& factor : group) result.push_back(factor.d1.get_num_rows());
  }
  return result;
}

bool same_hn(const std::vector<hnf::HN_factors>& actual, const std::vector<hnf::HN_factors>& expected) {
  if (actual.size() != expected.size()) return false;
  for (std::size_t i = 0; i < actual.size(); ++i) {
    if (actual[i].size() != expected[i].size()) return false;
    for (std::size_t j = 0; j < actual[i].size(); ++j) {
      const auto& a = actual[i][j];
      const auto& b = expected[i][j];
      if (a.slope_value != b.slope_value || a.d1.data != b.d1.data ||
          a.d1.real_row_degrees() != b.d1.real_row_degrees() || a.d1.real_col_degrees() != b.d1.real_col_degrees()) {
        return false;
      }
    }
  }
  return true;
}

bool same_cache(const hnf::F2Subspaces& actual, const hnf::F2Subspaces& expected) {
  if (actual.size() != expected.size()) return false;
  for (std::size_t rank = 0; rank < actual.size(); ++rank) {
    if (actual[rank].size() != expected[rank].size()) return false;
    for (std::size_t dimension = 0; dimension < actual[rank].size(); ++dimension) {
      if (actual[rank][dimension].size() != expected[rank][dimension].size()) return false;
      for (std::size_t entry = 0; entry < actual[rank][dimension].size(); ++entry) {
        const auto& a = actual[rank][dimension][entry];
        const auto& b = expected[rank][dimension][entry];
        if (a.get_num_rows() != b.get_num_rows() || a.get_num_cols() != b.get_num_cols() || a.data != b.data) {
          return false;
        }
      }
    }
  }
  return true;
}
}  // namespace

int main() {
  const std::vector<std::vector<Degree>> blocks{{{0, 0}}, {{1, 0}, {0, 1}}, {{1, 1}}};
  check(std::abs(hnf::normalized_support_area(blocks, {0, 0}, {2, 2}) - 0.25) < 1e-12, "clipped area");
  check(hnf::normalized_support_area({{{-1, -1}}}, {0, 0}, {2, 3}) == 1, "lower clipping");
  expect_throw<std::domain_error>([] { hnf::normalized_support_area({{}, {{0, 0}}}, {0, 0}, {1, 1}); },
                                  "negative area accepted");
  expect_throw<std::invalid_argument>([&] { hnf::normalized_support_area(blocks, {0, 0}, {0, 1}); },
                                      "zero-width rectangle accepted");
  expect_throw<std::invalid_argument>(
      [] { hnf::normalized_support_area({{{std::numeric_limits<double>::infinity(), 0}}}, {0, 0}, {1, 1}); },
      "infinite degree accepted");

  const std::size_t expected[] = {2, 5, 16};
  for (std::size_t rank = 1; rank <= 3; ++rank) {
    const auto spaces = hnf::enumerate_f2_subspaces(rank, 3);
    std::size_t count = 0;
    for (const auto& dimension : spaces.back()) count += dimension.size();
    check(count == expected[rank - 1], "incomplete Grassmannian");
    check(!spaces.back().back().empty(), "ambient subspace missing");
  }

  auto tied = interval(2);
  hnf::Presentation selected;
  hnf::F2Subspaces truncated(2);
  const auto maximal = hnf::find_scss_bruteforce(tied, truncated, selected, {{0, 0}, {2, 2}}, 2);
  check(maximal.d1.get_num_rows() == 2, "equal-slope maximal tied sum not selected");
  check(truncated.back().size() == 3, "same-sized truncated cache trusted");

  auto partial = hnf::enumerate_f2_subspaces(3, 3);
  partial[2][1].pop_back();
  auto rank_three = interval(3);
  hnf::Presentation partial_selected;
  hnf::find_scss_bruteforce(rank_three, partial, partial_selected, {{0, 0}, {2, 2}}, 3);
  check(partial[2][1].size() == 7, "partial nonempty cache trusted");

  auto duplicate = hnf::enumerate_f2_subspaces(3, 3);
  duplicate[2][1].back() = duplicate[2][1].front();
  hnf::find_scss_bruteforce(rank_three, duplicate, partial_selected, {{0, 0}, {2, 2}}, 3);
  check(duplicate[2][1].back().data != duplicate[2][1].front().data, "duplicate cache entry trusted");

  std::vector<hnf::HN_factors> rank_three_hn;
  hnf::F2Subspaces rank_three_cache;
  hnf::skyscraper_invariant(rank_three, rank_three_hn, rank_three_cache, {{0, 0}, {2, 2}}, 3);
  check(rank_three_hn.size() == 1 && rank_three_hn[0].size() == 1 && rank_three_hn[0][0].d1.get_num_rows() == 3,
        "rank-three HN decomposition");

  // Slopes compare exactly. Moving one relation by 2^-40 changes the slopes by
  // about 1.5e-13 relative: distinct doubles inside the former 1e-12 tie band.
  const std::pair<Degree, Degree> square{{0, 0}, {2, 2}};
  const double near = 1 + std::ldexp(1.0, -40);
  const auto hn_of = [&](const hnf::Presentation& presentation) {
    std::vector<hnf::HN_factors> hn;
    hnf::F2Subspaces cache;
    hnf::skyscraper_invariant(presentation, hn, cache, square, 3);
    return hn;
  };
  const double unit_slope = hnf::Uni_B1(intervals({1})).slope(square);
  const double near_slope = hnf::Uni_B1(intervals({near})).slope(square);
  const double near_pair_slope = hnf::Uni_B1(intervals({1, near})).slope(square);
  check(unit_slope == 4.0 / 3 && near_slope < near_pair_slope && near_pair_slope < unit_slope &&
            unit_slope - near_pair_slope < 1e-12 * unit_slope,
        "nearby slope fixture");
  const auto nearby_pair = hn_of(intervals({1, near}));
  check(ranks(nearby_pair) == std::vector<int>({1, 1}) && nearby_pair[0][0].slope_value == unit_slope &&
            nearby_pair[0][1].slope_value == near_slope,
        "slightly larger proper slope lost to larger rank");
  hnf::F2Subspaces pair_cache;
  hnf::Presentation pair_selected;
  const auto pair_maximum = hnf::find_scss_bruteforce(intervals({1, near}), pair_cache, pair_selected, square, 2);
  check(pair_maximum.d1.get_num_rows() == 1 && pair_maximum.slope_value == unit_slope &&
            pair_selected.data == graded_linalg::array<int>({{0}}),
        "nearby maximal subspace");
  const auto nearby_triple = hn_of(intervals({1, near, 1.5}));
  check(ranks(nearby_triple) == std::vector<int>({1, 1, 1}) && nearby_triple[0][0].slope_value == unit_slope,
        "slightly smaller larger-rank slope replaced maximum");
  const auto equal_triple = hn_of(intervals({1, 1, near}));
  check(ranks(equal_triple) == std::vector<int>({2, 1}) && equal_triple[0][0].slope_value == unit_slope &&
            equal_triple[0][1].slope_value == near_slope,
        "exactly equal slopes did not select larger rank");

  // Rank caps and the rank-zero/one shortcuts act before any cache use.
  hnf::F2Subspaces sentinel(1);
  const auto untouched = [&] { return sentinel.size() == 1 && sentinel[0].empty(); };
  std::vector<hnf::HN_factors> zero_hn;
  hnf::skyscraper_invariant(zero_rank(), zero_hn, sentinel, square, 0);
  check(zero_hn.size() == 1 && zero_hn[0].empty() && untouched(), "rank zero");
  std::vector<hnf::HN_factors> one_hn;
  hnf::skyscraper_invariant(intervals({1}), one_hn, sentinel, square, 1);
  check(ranks(one_hn) == std::vector<int>({1}) && one_hn[0][0].slope_value == unit_slope && untouched(), "rank one");
  const auto one_hn_before = one_hn;
  expect_throw<std::invalid_argument>(
      [&] { hnf::skyscraper_invariant(intervals({1}), one_hn, sentinel, {{0, 0}, {0, 2}}, 1); },
      "rank-one invalid bounds accepted");
  check(same_hn(one_hn, one_hn_before) && untouched(), "rank-one exception changed result");
  hnf::Presentation unused_selection;
  const auto one_maximum = hnf::find_scss_bruteforce(intervals({1}), sentinel, unused_selection, square, 1);
  check(one_maximum.slope_value == unit_slope && unused_selection.get_num_rows() == 0 && untouched(),
        "rank-one search");
  expect_throw<std::domain_error>(
      [&] { hnf::find_scss_bruteforce(zero_rank(), sentinel, unused_selection, square, 0); },
      "rank-zero search scored");
  expect_throw<std::length_error>(
      [&] {
        std::vector<hnf::HN_factors> hn;
        hnf::skyscraper_invariant(rank_three, hn, sentinel, square, 2);
      },
      "rank cap ignored");
  expect_throw<std::length_error>(
      [&] { hnf::find_scss_bruteforce(rank_three, sentinel, unused_selection, square, 2); }, "search rank cap ignored");
  check(untouched(), "rank checks reached the cache");

  // Caller caches: valid ones are kept as given, only through the needed rank;
  // duplicated, truncated, or invalid ones are replaced without changing results.
  const auto fresh = hnf::enumerate_f2_subspaces(3, 3);
  const auto oracle_input = intervals({1, near, 1.5});
  const auto oracle = nearby_triple;
  hnf::Presentation oracle_selected;
  auto oracle_cache = fresh;
  const auto oracle_maximum = hnf::find_scss_bruteforce(oracle_input, oracle_cache, oracle_selected, square, 3);
  check(same_cache(oracle_cache, fresh), "valid search cache replaced");
  auto wider = fresh;
  wider[2][1].clear();
  std::vector<hnf::HN_factors> wider_hn;
  hnf::skyscraper_invariant(intervals({1, near}), wider_hn, wider, square, 3);
  check(wider.size() == 3 && wider[2][1].empty() && same_hn(wider_hn, nearby_pair), "cache validated beyond need");
  auto lower = fresh;
  lower[0][1].clear();
  hnf::Presentation lower_selected;
  hnf::find_scss_bruteforce(oracle_input, lower, lower_selected, square, 3);
  check(lower[0][1].empty() && lower_selected.data == oracle_selected.data, "search validated other ranks");
  const std::size_t gr31 = fresh[2][1].size();
  for (std::size_t position = 0; position < gr31; ++position) {
    auto duplicated = fresh;
    duplicated[2][1][position] = duplicated[2][1][(position + 1) % gr31];
    auto truncated_entry = fresh;
    truncated_entry[2][1].erase(truncated_entry[2][1].begin() + static_cast<std::ptrdiff_t>(position));
    auto invalid = fresh;
    invalid[2][1][position] = fresh[1][1][position % fresh[1][1].size()];
    for (auto* cache : {&duplicated, &truncated_entry, &invalid}) {
      auto search_cache = *cache;
      hnf::Presentation selected_here;
      const auto maximum = hnf::find_scss_bruteforce(oracle_input, search_cache, selected_here, square, 3);
      check(same_cache(search_cache, fresh) && maximum.slope_value == oracle_maximum.slope_value &&
                maximum.d1.data == oracle_maximum.d1.data && selected_here.data == oracle_selected.data,
            "broken search cache changed result");
      std::vector<hnf::HN_factors> hn;
      hnf::skyscraper_invariant(oracle_input, hn, *cache, square, 3);
      check(same_cache(*cache, fresh) && same_hn(hn, oracle), "broken cache changed HN filtration");
    }
  }

  const auto module = interval();
  const auto result = hnf::fixed_grid_invariant({module, module}, {-1, 0}, {0}, {0, 0}, {2, 2}, 1);
  check(result.algorithm == "fixed-exhaustive" && result.complete_subspace_mode, "algorithm metadata");
  check(result.source_offsets == std::vector<std::size_t>({0, 0, 2}), "one record per grade/direct sum");
  check(result.slopes.size() == 2 && result.factor_ranks == std::vector<std::size_t>({1, 1}), "rank-one factors");
  check(result.factor_group_ids == std::vector<std::size_t>({0, 1}), "factor grouping");
  check(result.staircase_offsets == std::vector<std::size_t>({0, 1, 2}), "staircase offsets");
  check(result.corner_offsets == std::vector<std::size_t>({0, 1, 2}), "corner offsets");
  check(result.corners == std::vector<Degree>({{1, 1}, {1, 1}}), "corners");
  check(result.max_induced_rank == 1 && result.rank_cap == 1, "rank metadata");
  check(result.slope_tie_relative_tolerance == 0, "exact slope metadata");
  const auto nearby_grid = hnf::fixed_grid_invariant({intervals({1, near})}, {0}, {0}, {0, 0}, {2, 2}, 2);
  check(nearby_grid.source_offsets == std::vector<std::size_t>({0, 2}) &&
            nearby_grid.factor_ranks == std::vector<std::size_t>({1, 1}) &&
            nearby_grid.slopes == std::vector<double>({unit_slope, near_slope}) &&
            nearby_grid.factor_group_ids == std::vector<std::size_t>({0, 0}) &&
            nearby_grid.staircase_offsets == std::vector<std::size_t>({0, 1, 2}) &&
            nearby_grid.corner_offsets == std::vector<std::size_t>({0, 1, 2}) &&
            nearby_grid.corners == std::vector<Degree>({{1, 1}, {1, near}}),
        "nearby grid factors");
  const auto tied_grid = hnf::fixed_grid_invariant({tied}, {0}, {0}, {0, 0}, {2, 2}, 2);
  check(tied_grid.factor_ranks == std::vector<std::size_t>({2}) &&
            tied_grid.slopes == std::vector<double>({unit_slope}) &&
            tied_grid.staircase_offsets == std::vector<std::size_t>({0, 2}) &&
            tied_grid.corner_offsets == std::vector<std::size_t>({0, 1, 2}) &&
            tied_grid.corners == std::vector<Degree>({{1, 1}, {1, 1}}),
        "rank-two factor pieces");

  const auto empty_only = hnf::fixed_grid_invariant({tied}, {-1}, {0}, {0, 0}, {2, 2}, 1);
  check(empty_only.source_offsets == std::vector<std::size_t>({0, 0}), "empty grade missing");
  expect_throw<std::length_error>([&] { hnf::fixed_grid_invariant({tied}, {0}, {0}, {0, 0}, {2, 2}, 1); },
                                  "induced rank cap ignored");

  hnf::GridResult packed;
  packed.x_grid = {0, 1, 2, 3, 4};
  packed.y_grid = {0, 1, 2, 3, 4};
  packed.measure_lower = {0, 0};
  packed.measure_upper = {4, 4};
  packed.source_offsets = {0, 1};
  packed.source_offsets.resize(26, 1);
  packed.slopes = {0.5};
  packed.factor_ranks = {1};
  packed.factor_group_ids = {7};
  packed.staircase_offsets = {0, 1};
  packed.corner_offsets = {0, 1};
  packed.corners = {{4, 4}};
  const auto landscape = hnf::filtered_landscape(packed, 0.5, 2);
  check(landscape.size() == 50, "landscape shape");
  check(landscape[0] == 0 && landscape[6] == 1 && landscape[12] == 2 && landscape[18] == 1 && landscape[24] == 0,
        "landscape values");
  check(std::all_of(landscape.begin() + 25, landscape.end(), [](double value) { return value == 0; }),
        "landscape levels");

  const std::string hnf1_path = "skyscraper-core-test.HNF1";
  hnf::write_sky(packed, hnf1_path, "HNF1", "xy");
  const auto hnf1 = hnf::read_sky(hnf1_path, "xy");
  check(hnf1.version == "HNF1" && !hnf1.grouping_lost, "HNF1 metadata");
  check(hnf1.result.x_grid == packed.x_grid && hnf1.result.y_grid == packed.y_grid &&
            hnf1.result.source_offsets == packed.source_offsets && hnf1.result.slopes == packed.slopes &&
            hnf1.result.factor_ranks == packed.factor_ranks &&
            hnf1.result.factor_group_ids == packed.factor_group_ids &&
            hnf1.result.staircase_offsets == packed.staircase_offsets &&
            hnf1.result.corner_offsets == packed.corner_offsets && hnf1.result.corners == packed.corners,
        "HNF1 roundtrip");
  auto replacement = packed;
  replacement.slopes = {0.75};
  hnf::write_sky(replacement, hnf1_path, "HNF1", "xy");
  check(hnf::read_sky(hnf1_path, "xy").result.slopes == replacement.slopes, "atomic write did not replace destination");
  std::remove(hnf1_path.c_str());

  const std::string legacy_path = "skyscraper-core-test.HNF";
  hnf::write_sky(packed, legacy_path, "HNF", "yx");
  const auto legacy = hnf::read_sky(legacy_path, "yx");
  std::remove(legacy_path.c_str());
  check(legacy.version == "HNF" && legacy.grouping_lost, "legacy metadata");
  check(legacy.result.x_grid == packed.x_grid && legacy.result.y_grid == packed.y_grid &&
            legacy.result.source_offsets == packed.source_offsets && legacy.result.slopes == packed.slopes &&
            legacy.result.corners == packed.corners,
        "legacy roundtrip");

  auto empty_piece = packed;
  empty_piece.corner_offsets = {0, 0};
  empty_piece.corners.clear();
  hnf::write_sky(empty_piece, hnf1_path, "HNF1", "xy");
  check(hnf::read_sky(hnf1_path, "xy").result.corner_offsets == empty_piece.corner_offsets,
        "empty HNF1 piece roundtrip");
  std::remove(hnf1_path.c_str());
  expect_throw<std::invalid_argument>([&] { hnf::write_sky(empty_piece, legacy_path, "HNF", "xy"); },
                                      "empty legacy piece accepted");

  {
    std::ofstream file(hnf1_path);
    file << "HNF1\norientation,xy\nbounds,0,0,1,1\nx,0,1\ny,0,1\nF,0,1,0\nP,(1;1)\n";
  }
  expect_throw<std::invalid_argument>([&] { hnf::read_sky(hnf1_path, "xy"); }, "truncated HNF1 accepted");
  std::remove(hnf1_path.c_str());

  {
    std::ofstream file(legacy_path);
    file << "HNF\n2,2\n(0,0),(1,1),(1,1)\nG,0,0,(0,0)\n1\n";
  }
  expect_throw<std::invalid_argument>([&] { hnf::read_sky(legacy_path, "xy"); }, "empty legacy piece accepted");
  std::remove(legacy_path.c_str());

  for (const auto& [record, message] : {
           std::pair{"G,1,2,(14,103)", "historical row-column grid record"},
           std::pair{"G,2,1,(14,103)", "column-row compatibility grid record"},
       }) {
    std::ofstream file(legacy_path);
    file << "HNF\n3,2\n(10,100),(14.000000000000002,103.00000000000001),(2,3)\n" << record << "\n1,(20;200)\n";
    file.close();
    const auto parsed = hnf::read_sky(legacy_path, "xy");
    check(parsed.result.source_offsets == std::vector<std::size_t>({0, 0, 0, 0, 0, 0, 1}), message);
    check(parsed.result.corners == std::vector<Degree>({{20, 200}}), message);
  }
  std::remove(legacy_path.c_str());

  for (const auto& [record, message] : {
           std::pair{"G,2,1,(1e-16,2e-16)", "fine historical row-column grid record"},
           std::pair{"G,1,2,(1e-16,2e-16)", "fine column-row compatibility grid record"},
       }) {
    std::ofstream file(legacy_path);
    file << "HNF\n3,3\n(0,0),(2e-16,2e-16),(1e-16,1e-16)\n" << record << "\n1,(1;1)\n";
    file.close();
    const auto parsed = hnf::read_sky(legacy_path, "xy");
    check(parsed.result.source_offsets == std::vector<std::size_t>({0, 0, 0, 0, 0, 0, 0, 0, 1, 1}), message);
  }
  std::remove(legacy_path.c_str());

  const auto historical_fixture =
      std::filesystem::path(__FILE__).parent_path().parent_path() / "example_files/sky/two_circles.sky";
  const auto historical = hnf::read_sky(historical_fixture.string(), "xy");
  check(historical.result.x_grid.size() == 100 && historical.result.y_grid.size() == 100 &&
            historical.result.source_offsets.size() == 10001 && !historical.result.slopes.empty(),
        "historical legacy fixture");

  {
    std::ofstream file(legacy_path);
    file << "preserve";
  }
  expect_throw<std::invalid_argument>([&] { hnf::write_sky(empty_piece, legacy_path, "HNF", "xy"); },
                                      "invalid legacy write accepted");
  std::ifstream preserved(legacy_path);
  std::string preserved_content;
  preserved >> preserved_content;
  check(preserved_content == "preserve", "invalid write destroyed destination");
  std::remove(legacy_path.c_str());

  const std::string destination_directory = "skyscraper-core-test-directory";
  std::filesystem::create_directory(destination_directory);
  expect_throw<std::runtime_error>([&] { hnf::write_sky(packed, destination_directory, "HNF1", "xy"); },
                                   "rename over directory accepted");
  for (const auto& entry : std::filesystem::directory_iterator(".")) {
#ifdef _WIN32
    const std::string temporary_prefix = destination_directory + ".tmp.";
#else
    const std::string temporary_prefix = ".sky.tmp.";
#endif
    check(entry.path().filename().string().rfind(temporary_prefix, 0) != 0,
          "failed atomic write left temporary output");
  }
  std::filesystem::remove(destination_directory);

#ifndef _WIN32
  const std::string unsafe_directory = "skyscraper-core-unsafe-directory";
  std::filesystem::create_directory(unsafe_directory);
  std::filesystem::permissions(unsafe_directory, std::filesystem::perms::all, std::filesystem::perm_options::replace);
  expect_throw<std::runtime_error>([&] { hnf::write_sky(packed, unsafe_directory + "/data.HNF1", "HNF1", "xy"); },
                                   "shared non-sticky output directory accepted");
  std::filesystem::remove(unsafe_directory);
#endif

  hnf::GridResult sparse_grid;
  sparse_grid.x_grid.resize(512);
  sparse_grid.y_grid.resize(512);
  std::iota(sparse_grid.x_grid.begin(), sparse_grid.x_grid.end(), 0.0);
  std::iota(sparse_grid.y_grid.begin(), sparse_grid.y_grid.end(), 0.0);
  sparse_grid.measure_lower = {0, 0};
  sparse_grid.measure_upper = {511, 511};
  sparse_grid.source_offsets.resize(512 * 512 + 1);
  sparse_grid.staircase_offsets = {0};
  sparse_grid.corner_offsets = {0};
  hnf::write_sky(sparse_grid, hnf1_path, "HNF1", "xy");
  check(hnf::read_sky(hnf1_path, "xy").result.source_offsets.size() == sparse_grid.source_offsets.size(),
        "sparse HNF1 writer-reader policy mismatch");
  std::remove(hnf1_path.c_str());

  const std::size_t cell_limit = (64 << 20) / sizeof(std::size_t) - 1;
  const std::size_t oversized_side = static_cast<std::size_t>(std::sqrt(static_cast<double>(cell_limit))) + 1;
  hnf::GridResult oversized_grid;
  oversized_grid.x_grid.resize(oversized_side);
  oversized_grid.y_grid.resize(oversized_side);
  std::iota(oversized_grid.x_grid.begin(), oversized_grid.x_grid.end(), 0.0);
  std::iota(oversized_grid.y_grid.begin(), oversized_grid.y_grid.end(), 0.0);
  oversized_grid.measure_lower = {0, 0};
  oversized_grid.measure_upper = {static_cast<double>(oversized_side - 1), static_cast<double>(oversized_side - 1)};
  oversized_grid.source_offsets.resize(oversized_side * oversized_side + 1);
  oversized_grid.staircase_offsets = {0};
  oversized_grid.corner_offsets = {0};
  expect_throw<std::length_error>([&] { hnf::write_sky(oversized_grid, hnf1_path, "HNF1", "xy"); },
                                  "oversized HNF1 writer accepted grid");

  {
    std::ofstream file(hnf1_path);
    file << "HNF1\norientation,xy\nbounds,0,0,1,1\nx";
    for (std::size_t i = 0; i < oversized_side; ++i) file << ',' << i;
    file << "\ny";
    for (std::size_t i = 0; i < oversized_side; ++i) file << ',' << i;
    file << "\nEND,0,0,0\n";
  }
  expect_throw<std::invalid_argument>([&] { hnf::read_sky(hnf1_path, "xy"); }, "amplified HNF1 grid accepted");
  std::remove(hnf1_path.c_str());

  auto overflowing_grid = packed;
  overflowing_grid.x_grid = {-std::numeric_limits<double>::max(), 0, std::numeric_limits<double>::max()};
  overflowing_grid.source_offsets = {0, 1};
  overflowing_grid.source_offsets.resize(16, 1);
  expect_throw<std::invalid_argument>([&] { hnf::filtered_landscape(overflowing_grid, 0, 1); },
                                      "overflowing grid span accepted");

  auto underflowing_direction = packed;
  underflowing_direction.x_grid = {0, std::numeric_limits<double>::max()};
  underflowing_direction.y_grid = {0, std::numeric_limits<double>::denorm_min()};
  underflowing_direction.source_offsets = {0, 1, 1, 1, 1};
  expect_throw<std::invalid_argument>([&] { hnf::filtered_landscape(underflowing_direction, 0, 1); },
                                      "underflowing landscape direction accepted");
}
