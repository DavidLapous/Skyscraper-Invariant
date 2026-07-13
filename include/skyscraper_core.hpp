#pragma once

#include "grlina/graded_linalg.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace hnf {

using Degree = graded_linalg::r2degree;
using Presentation = graded_linalg::R2GradedSparseMatrix<int>;
using F2Subspaces = std::vector<std::vector<std::vector<graded_linalg::SparseMatrix<int>>>>;

double normalized_support_area(const std::vector<std::vector<Degree>>& degree_blocks,
                               const Degree& lower,
                               const Degree& upper);
F2Subspaces enumerate_f2_subspaces(std::size_t ambient_rank, std::size_t max_rank);

struct GridResult {
  std::vector<double> x_grid;
  std::vector<double> y_grid;
  Degree measure_lower;
  Degree measure_upper;
  std::size_t max_induced_rank = 0;
  std::size_t rank_cap = 0;
  bool complete_subspace_mode = true;
  std::string algorithm = "fixed-exhaustive";
  std::string field = "F2";
  std::string coordinate_order = "y-major,x-minor";
  std::string backend_revision = "9c484a798aca448f7c6a9305a249b57e9bb389c9+multipers-core-v1";
  double slope_tie_relative_tolerance = 1e-12;

  std::vector<std::size_t> source_offsets;
  std::vector<double> slopes;
  std::vector<std::size_t> factor_ranks;
  std::vector<std::size_t> factor_group_ids;
  std::vector<std::size_t> staircase_offsets;
  std::vector<std::size_t> corner_offsets;
  std::vector<Degree> corners;
};

struct SkyFile {
  GridResult result;
  std::string version;
  bool grouping_lost = false;
};

GridResult fixed_grid_invariant(const std::vector<Presentation>& indecomposable_summands,
                                const std::vector<double>& x_grid,
                                const std::vector<double>& y_grid,
                                const Degree& lower,
                                const Degree& upper,
                                std::size_t max_rank = 7);

std::vector<double> filtered_landscape(const GridResult& result, double theta, std::size_t levels);
void write_sky(const GridResult& result,
               const std::string& filename,
               const std::string& version = "HNF1",
               const std::string& orientation = "xy");
SkyFile read_sky(const std::string& filename, const std::string& orientation);

}  // namespace hnf
