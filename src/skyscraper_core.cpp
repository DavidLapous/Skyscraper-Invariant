#include "skyscraper_core.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hnf {

double normalized_support_area(const std::vector<std::vector<Degree>>& degree_blocks,
                               const Degree& lower, const Degree& upper) {
  const double width = upper.first - lower.first;
  const double height = upper.second - lower.second;
  const double rectangle_area = width * height;
  if (!std::isfinite(lower.first) || !std::isfinite(lower.second) || !std::isfinite(upper.first) ||
      !std::isfinite(upper.second) || width <= 0 || height <= 0 || !std::isfinite(rectangle_area) ||
      rectangle_area <= 0) {
    throw std::invalid_argument("support rectangle must be finite with upper coordinates greater than lower coordinates");
  }
  if (degree_blocks.empty()) {
    throw std::invalid_argument("free resolution must contain at least one degree block");
  }

  double area = 0;
  for (std::size_t j = 0; j < degree_blocks.size(); ++j) {
    for (const auto& degree : degree_blocks[j]) {
      if (!std::isfinite(degree.first) || !std::isfinite(degree.second)) {
        throw std::invalid_argument("free-resolution degree must be finite");
      }
      const double contribution = std::max(0.0, upper.first - std::max(lower.first, degree.first)) *
                                  std::max(0.0, upper.second - std::max(lower.second, degree.second));
      area += (j % 2 == 0 ? contribution : -contribution);
    }
  }
  if (!std::isfinite(area)) {
    throw std::domain_error("support area is not finite");
  }
  const double normalized = area / rectangle_area;
  if (normalized < -1e-12) {
    throw std::domain_error("free resolution has materially negative support area");
  }
  return std::max(0.0, normalized);
}

F2Subspaces enumerate_f2_subspaces(std::size_t ambient_rank, std::size_t max_rank) {
  if (ambient_rank > max_rank) {
    throw std::length_error("ambient rank exceeds configured max_rank");
  }
  if (ambient_rank == 0) {
    return {};
  }
  return graded_linalg::sparse_seperated_grassmannians<int>(static_cast<int>(ambient_rank));
}

}  // namespace hnf
