#include "skyscraper_core.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <tuple>
#ifndef _WIN32
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace hnf {

double normalized_support_area(const std::vector<std::vector<Degree>>& degree_blocks,
                               const Degree& lower,
                               const Degree& upper) {
  const double width = upper[0] - lower[0];
  const double height = upper[1] - lower[1];
  const double rectangle_area = width * height;
  if (!std::isfinite(lower[0]) || !std::isfinite(lower[1]) || !std::isfinite(upper[0]) ||
      !std::isfinite(upper[1]) || width <= 0 || height <= 0 || !std::isfinite(rectangle_area) ||
      rectangle_area <= 0) {
    throw std::invalid_argument(
        "support rectangle must be finite with upper coordinates greater than lower coordinates");
  }
  if (degree_blocks.empty()) {
    throw std::invalid_argument("free resolution must contain at least one degree block");
  }

  double area = 0;
  for (std::size_t j = 0; j < degree_blocks.size(); ++j) {
    for (const auto& degree : degree_blocks[j]) {
      if (!std::isfinite(degree[0]) || !std::isfinite(degree[1])) {
        throw std::invalid_argument("free-resolution degree must be finite");
      }
      const double contribution = std::max(0.0, upper[0] - std::max(lower[0], degree[0])) *
                                  std::max(0.0, upper[1] - std::max(lower[1], degree[1]));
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

namespace {

void validate_orientation(const std::string& orientation) {
  if (orientation != "xy" && orientation != "yx") {
    throw std::invalid_argument("orientation must be 'xy' or 'yx'");
  }
}

std::size_t grid_size(std::size_t nx, std::size_t ny) {
  if (ny != 0 && nx > std::numeric_limits<std::size_t>::max() / ny) {
    throw std::length_error("grid is too large");
  }
  const std::size_t size = nx * ny;
  if (size == std::numeric_limits<std::size_t>::max()) throw std::length_error("grid is too large");
  return size;
}

void validate_grid_budget(std::size_t num_cells) {
  constexpr std::size_t maximum_bytes = 64 << 20;
  if (num_cells >= std::numeric_limits<std::size_t>::max() / sizeof(std::size_t)) {
    throw std::length_error("grid exceeds HNF1 cell limit");
  }
  const std::size_t source_offset_bytes = (num_cells + 1) * sizeof(std::size_t);
  if (source_offset_bytes > maximum_bytes) throw std::length_error("grid exceeds HNF1 cell limit");
}

void validate_grid_result(const GridResult& result) {
  const std::size_t num_cells = grid_size(result.x_grid.size(), result.y_grid.size());
  if (result.x_grid.empty() || result.y_grid.empty() || result.source_offsets.size() != num_cells + 1 ||
      result.source_offsets.front() != 0 || result.source_offsets.back() != result.slopes.size() ||
      result.factor_ranks.size() != result.slopes.size() || result.factor_group_ids.size() != result.slopes.size() ||
      result.staircase_offsets.size() != result.slopes.size() + 1 || result.staircase_offsets.front() != 0 ||
      result.corner_offsets.size() != result.staircase_offsets.back() + 1 || result.corner_offsets.front() != 0 ||
      result.corner_offsets.back() != result.corners.size()) {
    throw std::invalid_argument("invalid packed skyscraper invariant");
  }
  if (!std::is_sorted(result.source_offsets.begin(), result.source_offsets.end()) ||
      !std::is_sorted(result.staircase_offsets.begin(), result.staircase_offsets.end()) ||
      !std::is_sorted(result.corner_offsets.begin(), result.corner_offsets.end())) {
    throw std::invalid_argument("packed offsets must be nondecreasing");
  }
  for (std::size_t factor = 0; factor < result.slopes.size(); ++factor) {
    if (result.staircase_offsets[factor + 1] - result.staircase_offsets[factor] != result.factor_ranks[factor]) {
      throw std::invalid_argument("factor rank does not match staircase count");
    }
  }
  const auto finite = [](double value) { return std::isfinite(value); };
  if (!std::all_of(result.x_grid.begin(), result.x_grid.end(), finite) ||
      !std::all_of(result.y_grid.begin(), result.y_grid.end(), finite) ||
      !std::all_of(result.slopes.begin(), result.slopes.end(), finite) ||
      !std::all_of(result.corners.begin(), result.corners.end(), [&](const Degree& corner) {
        return finite(corner[0]) && finite(corner[1]);
      })) {
    throw std::invalid_argument("grids, slopes, and corners must be finite");
  }
  for (const auto* grid : {&result.x_grid, &result.y_grid}) {
    for (std::size_t i = 1; i < grid->size(); ++i) {
      const double step = (*grid)[i] - (*grid)[i - 1];
      if (!(step > 0) || !std::isfinite(step)) {
        throw std::invalid_argument("grid axes must be strictly increasing");
      }
    }
  }
  const double width = result.measure_upper[0] - result.measure_lower[0];
  const double height = result.measure_upper[1] - result.measure_lower[1];
  if (!finite(result.measure_lower[0]) || !finite(result.measure_lower[1]) ||
      !finite(result.measure_upper[0]) || !finite(result.measure_upper[1]) || !(width > 0) || !(height > 0) ||
      !finite(width) || !finite(height)) {
    throw std::invalid_argument("measure bounds must define a finite nonempty rectangle");
  }
}

#ifndef _WIN32
class FileDescriptorBuffer final : public std::streambuf {
 public:
  explicit FileDescriptorBuffer(int descriptor) : descriptor_(descriptor) { setp(buffer_, buffer_ + sizeof(buffer_)); }

  ~FileDescriptorBuffer() override { sync(); }

 protected:
  int sync() override { return flush() ? 0 : -1; }

  int_type overflow(int_type character) override {
    if (!flush()) return traits_type::eof();
    if (!traits_type::eq_int_type(character, traits_type::eof())) {
      *pptr() = traits_type::to_char_type(character);
      pbump(1);
    }
    return traits_type::not_eof(character);
  }

 private:
  bool flush() {
    std::ptrdiff_t remaining = pptr() - pbase();
    const char* data = pbase();
    while (remaining > 0) {
      const ssize_t written = ::write(descriptor_, data, static_cast<std::size_t>(remaining));
      if (written < 0 && errno == EINTR) continue;
      if (written <= 0) return false;
      data += written;
      remaining -= written;
    }
    setp(buffer_, buffer_ + sizeof(buffer_));
    return true;
  }

  int descriptor_;
  char buffer_[8192];
};
#endif

class AtomicOutput {
 public:
  explicit AtomicOutput(const std::string& filename) : filename_(filename) {
    static std::atomic<std::uint64_t> counter{0};
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
#ifndef _WIN32
    const auto parent = std::filesystem::path(filename).has_parent_path()
                            ? std::filesystem::path(filename).parent_path()
                            : std::filesystem::path(".");
    destination_name_ = std::filesystem::path(filename).filename().string();
    parent_descriptor_ = ::open(parent.c_str(), O_RDONLY | O_DIRECTORY);
    struct stat parent_status{};
    if (destination_name_.empty() || parent_descriptor_ < 0 || ::fstat(parent_descriptor_, &parent_status) != 0 ||
        !S_ISDIR(parent_status.st_mode) || (parent_status.st_uid != ::geteuid() && parent_status.st_uid != 0) ||
        ((parent_status.st_mode & (S_IWGRP | S_IWOTH)) != 0 && (parent_status.st_mode & S_ISVTX) == 0)) {
      cleanup_posix();
      throw std::runtime_error("sky output parent directory is not trusted");
    }
    for (std::size_t attempt = 0; attempt < 100; ++attempt) {
      temporary_name_ =
          ".sky.tmp." + std::to_string(nonce) + "." + std::to_string(counter++) + "." + std::to_string(attempt);
      if (::mkdirat(parent_descriptor_, temporary_name_.c_str(), 0700) == 0) break;
      temporary_name_.clear();
    }
    if (temporary_name_.empty()) {
      cleanup_posix();
      throw std::runtime_error("cannot create temporary sky directory");
    }
    temporary_descriptor_ = ::openat(parent_descriptor_, temporary_name_.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW);
    if (temporary_descriptor_ >= 0) {
      output_descriptor_ = ::openat(temporary_descriptor_, "output", O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW, 0600);
    }
    if (output_descriptor_ < 0) {
      cleanup_posix();
      throw std::runtime_error("cannot create private temporary sky file");
    }
    try {
      buffer_ = std::make_unique<FileDescriptorBuffer>(output_descriptor_);
      stream_ = std::make_unique<std::ostream>(buffer_.get());
    } catch (...) {
      cleanup_posix();
      throw;
    }
#else
    for (std::size_t attempt = 0; attempt < 100; ++attempt) {
      temporary_directory_ =
          filename + ".tmp." + std::to_string(nonce) + "." + std::to_string(counter++) + "." + std::to_string(attempt);
      std::error_code error;
      const bool created = std::filesystem::create_directory(temporary_directory_, error);
      if (created) break;
      temporary_directory_.clear();
    }
    if (temporary_directory_.empty()) throw std::runtime_error("cannot create temporary sky directory");
    temporary_ = temporary_directory_ + "/output";
    stream_.open(temporary_);
    if (!stream_) {
      std::error_code error;
      std::filesystem::remove(temporary_directory_, error);
      throw std::runtime_error("cannot open temporary sky file for writing");
    }
#endif
  }

  ~AtomicOutput() {
#ifndef _WIN32
    cleanup_posix();
#else
    stream_.close();
    std::error_code error;
    if (!committed_) std::filesystem::remove(temporary_, error);
    std::filesystem::remove(temporary_directory_, error);
#endif
  }

  std::ostream& stream() {
#ifndef _WIN32
    return *stream_;
#else
    return stream_;
#endif
  }

  void commit() {
#ifndef _WIN32
    stream_->flush();
    if (!*stream_ || ::fsync(output_descriptor_) != 0) throw std::runtime_error("failed to write sky file");
    stream_.reset();
    buffer_.reset();
    const int output_descriptor = output_descriptor_;
    output_descriptor_ = -1;
    if (::close(output_descriptor) != 0) throw std::runtime_error("failed to write sky file");
    if (::renameat(temporary_descriptor_, "output", parent_descriptor_, destination_name_.c_str()) != 0) {
      throw std::runtime_error("failed to replace sky file");
    }
    committed_ = true;
    ::close(temporary_descriptor_);
    temporary_descriptor_ = -1;
    ::unlinkat(parent_descriptor_, temporary_name_.c_str(), AT_REMOVEDIR);
#else
    stream_.flush();
    stream_.close();
    if (!stream_) throw std::runtime_error("failed to write sky file");
    if (std::rename(temporary_.c_str(), filename_.c_str()) != 0) {
      throw std::runtime_error("failed to replace sky file");
    }
    std::error_code error;
    std::filesystem::remove(temporary_directory_, error);
    committed_ = true;
#endif
  }

 private:
#ifndef _WIN32
  void cleanup_posix() noexcept {
    stream_.reset();
    buffer_.reset();
    if (output_descriptor_ >= 0) {
      ::close(output_descriptor_);
      output_descriptor_ = -1;
    }
    if (temporary_descriptor_ >= 0) {
      if (!committed_) ::unlinkat(temporary_descriptor_, "output", 0);
      ::close(temporary_descriptor_);
      temporary_descriptor_ = -1;
    }
    if (parent_descriptor_ >= 0) {
      if (!temporary_name_.empty()) ::unlinkat(parent_descriptor_, temporary_name_.c_str(), AT_REMOVEDIR);
      ::close(parent_descriptor_);
      parent_descriptor_ = -1;
    }
  }

  std::string destination_name_;
  std::string temporary_name_;
  int parent_descriptor_ = -1;
  int temporary_descriptor_ = -1;
  int output_descriptor_ = -1;
  std::unique_ptr<FileDescriptorBuffer> buffer_;
  std::unique_ptr<std::ostream> stream_;
#else
  std::string temporary_directory_;
  std::string temporary_;
  std::ofstream stream_;
#endif
  std::string filename_;
  bool committed_ = false;
};

std::string trim(std::string value) {
  const auto first = std::find_if_not(value.begin(), value.end(), [](unsigned char c) { return std::isspace(c); });
  const auto last =
      std::find_if_not(value.rbegin(), value.rend(), [](unsigned char c) { return std::isspace(c); }).base();
  return first < last ? std::string(first, last) : std::string();
}

std::vector<std::string> split(const std::string& value, char delimiter) {
  std::vector<std::string> fields;
  std::istringstream stream(value);
  std::string field;
  while (std::getline(stream, field, delimiter)) fields.push_back(trim(std::move(field)));
  return fields;
}

double parse_double(const std::string& value) {
  try {
    const std::string stripped = trim(value);
    std::size_t position = 0;
    const double parsed = std::stod(stripped, &position);
    if (position != stripped.size() || !std::isfinite(parsed)) throw std::invalid_argument("invalid finite number");
    return parsed;
  } catch (const std::exception&) {
    throw std::invalid_argument("invalid finite number");
  }
}

std::size_t parse_size(const std::string& value) {
  try {
    const std::string stripped = trim(value);
    if (stripped.empty() || stripped.front() == '-') throw std::invalid_argument("invalid nonnegative integer");
    std::size_t position = 0;
    const auto parsed = std::stoull(stripped, &position);
    if (position != stripped.size() || parsed > std::numeric_limits<std::size_t>::max()) {
      throw std::invalid_argument("invalid nonnegative integer");
    }
    return static_cast<std::size_t>(parsed);
  } catch (const std::exception&) {
    throw std::invalid_argument("invalid nonnegative integer");
  }
}

Degree parse_corner(const std::string& value, char delimiter, const std::string& orientation) {
  const std::string stripped = trim(value);
  if (stripped.size() < 3 || stripped.front() != '(' || stripped.back() != ')') {
    throw std::invalid_argument("malformed corner");
  }
  const auto fields = split(stripped.substr(1, stripped.size() - 2), delimiter);
  if (fields.size() != 2) throw std::invalid_argument("malformed corner");
  const Degree corner{parse_double(fields[0]), parse_double(fields[1])};
  return orientation == "xy" ? corner : Degree{corner[1], corner[0]};
}

std::string number(double value) {
  std::ostringstream stream;
  stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
  return stream.str();
}

bool nearly_equal(double left, double right, double maximum_tolerance = std::numeric_limits<double>::infinity()) {
  const double scale = std::max({1.0, std::abs(left), std::abs(right)});
  const double tolerance = std::min(32 * std::numeric_limits<double>::epsilon() * scale, maximum_tolerance);
  return std::abs(left - right) <= tolerance;
}

GridResult pack_factors(
    std::vector<double> x_grid,
    std::vector<double> y_grid,
    const Degree& lower,
    const Degree& upper,
    const std::vector<std::tuple<std::size_t, double, std::size_t, std::vector<std::vector<Degree>>>>& factors) {
  GridResult result;
  result.x_grid = std::move(x_grid);
  result.y_grid = std::move(y_grid);
  result.measure_lower = lower;
  result.measure_upper = upper;
  result.source_offsets.push_back(0);
  result.staircase_offsets.push_back(0);
  result.corner_offsets.push_back(0);
  std::size_t position = 0;
  for (std::size_t cell = 0; cell < grid_size(result.x_grid.size(), result.y_grid.size()); ++cell) {
    while (position < factors.size() && std::get<0>(factors[position]) == cell) {
      const auto& [factor_cell, slope, group, pieces] = factors[position++];
      (void)factor_cell;
      result.slopes.push_back(slope);
      result.factor_ranks.push_back(pieces.size());
      result.factor_group_ids.push_back(group);
      for (const auto& piece : pieces) {
        result.corners.insert(result.corners.end(), piece.begin(), piece.end());
        result.corner_offsets.push_back(result.corners.size());
      }
      result.staircase_offsets.push_back(result.staircase_offsets.back() + pieces.size());
    }
    result.source_offsets.push_back(result.slopes.size());
  }
  validate_grid_result(result);
  return result;
}

SkyFile read_hnf1(std::istream& input, const std::string& orientation) {
  std::string line;
  if (!std::getline(input, line) || trim(line) != "orientation," + orientation) {
    throw std::invalid_argument("HNF1 orientation does not match requested orientation");
  }
  if (!std::getline(input, line)) throw std::invalid_argument("missing bounds");
  auto fields = split(line, ',');
  if (fields.size() != 5 || fields[0] != "bounds") throw std::invalid_argument("malformed bounds");
  const Degree lower{parse_double(fields[1]), parse_double(fields[2])};
  const Degree upper{parse_double(fields[3]), parse_double(fields[4])};

  auto read_axis = [&](const char* name) {
    if (!std::getline(input, line)) throw std::invalid_argument("missing grid axis");
    const auto axis_fields = split(line, ',');
    if (axis_fields.size() < 2 || axis_fields[0] != name) throw std::invalid_argument("malformed grid axis");
    std::vector<double> axis;
    axis.reserve(axis_fields.size() - 1);
    for (std::size_t i = 1; i < axis_fields.size(); ++i) axis.push_back(parse_double(axis_fields[i]));
    return axis;
  };
  auto first = read_axis("x");
  auto second = read_axis("y");
  auto x_grid = orientation == "xy" ? first : second;
  auto y_grid = orientation == "xy" ? second : first;
  const std::size_t num_cells = grid_size(x_grid.size(), y_grid.size());
  validate_grid_budget(num_cells);

  using Factor = std::tuple<std::size_t, double, std::size_t, std::vector<std::vector<Degree>>>;
  std::vector<Factor> factors;
  Factor* current = nullptr;
  bool ended = false;
  while (std::getline(input, line)) {
    fields = split(line, ',');
    if (fields.size() == 4 && fields[0] == "F") {
      const std::size_t cell = parse_size(fields[1]);
      if (cell >= num_cells || (!factors.empty() && cell < std::get<0>(factors.back()))) {
        throw std::invalid_argument("invalid factor cell");
      }
      factors.emplace_back(cell, parse_double(fields[2]), parse_size(fields[3]), std::vector<std::vector<Degree>>{});
      current = &factors.back();
    } else if (!fields.empty() && fields[0] == "P" && current != nullptr) {
      std::vector<Degree> corners;
      corners.reserve(fields.size() - 1);
      for (std::size_t i = 1; i < fields.size(); ++i) corners.push_back(parse_corner(fields[i], ';', orientation));
      std::get<3>(*current).push_back(std::move(corners));
    } else if (fields.size() == 4 && fields[0] == "END") {
      std::size_t pieces = 0;
      std::size_t corners = 0;
      for (const auto& factor : factors) {
        pieces += std::get<3>(factor).size();
        for (const auto& piece : std::get<3>(factor)) corners += piece.size();
      }
      if (parse_size(fields[1]) != factors.size() || parse_size(fields[2]) != pieces ||
          parse_size(fields[3]) != corners) {
        throw std::invalid_argument("incorrect HNF1 footer");
      }
      ended = true;
      while (std::getline(input, line)) {
        if (!trim(line).empty()) throw std::invalid_argument("records after HNF1 footer");
      }
      break;
    } else {
      throw std::invalid_argument("malformed HNF1 record");
    }
  }
  if (!ended) throw std::invalid_argument("missing HNF1 footer");
  return {pack_factors(std::move(x_grid), std::move(y_grid), lower, upper, factors), "HNF1", false};
}

SkyFile read_legacy_hnf(std::istream& input, const std::string& orientation, std::size_t file_size) {
  std::string line;
  if (!std::getline(input, line)) throw std::invalid_argument("missing grid dimensions");
  auto fields = split(line, ',');
  if (fields.size() != 2) throw std::invalid_argument("malformed grid dimensions");
  const std::size_t first_size = parse_size(fields[0]);
  const std::size_t second_size = parse_size(fields[1]);
  if (first_size == 0 || second_size == 0) throw std::invalid_argument("empty grid axis");
  const std::size_t num_cells = grid_size(first_size, second_size);
  if (num_cells > file_size) throw std::length_error("declared grid exceeds file size");

  if (!std::getline(input, line)) throw std::invalid_argument("missing lattice data");
  static const std::regex pair_pattern(R"(\(\s*([^,()]+)\s*,\s*([^()]+)\s*\))");
  std::vector<Degree> pairs;
  std::size_t consumed = 0;
  for (auto it = std::sregex_iterator(line.begin(), line.end(), pair_pattern); it != std::sregex_iterator(); ++it) {
    const std::string separator = trim(line.substr(consumed, it->position() - consumed));
    if ((!pairs.empty() && separator != ",") || (pairs.empty() && !separator.empty())) {
      throw std::invalid_argument("malformed lattice data");
    }
    pairs.push_back({parse_double((*it)[1]), parse_double((*it)[2])});
    consumed = it->position() + it->length();
  }
  if (pairs.size() != 3 || !trim(line.substr(consumed)).empty() || pairs[2][0] <= 0 || pairs[2][1] <= 0) {
    throw std::invalid_argument("malformed lattice data");
  }
  std::vector<double> first(first_size), second(second_size);
  for (std::size_t i = 0; i < first_size; ++i) first[i] = pairs[0][0] + i * pairs[2][0];
  for (std::size_t i = 0; i < second_size; ++i) second[i] = pairs[0][1] + i * pairs[2][1];
  if (!nearly_equal(pairs[1][0], first.back()) || !nearly_equal(pairs[1][1], second.back())) {
    throw std::invalid_argument("lattice endpoint does not match dimensions and step");
  }
  auto x_grid = orientation == "xy" ? first : second;
  auto y_grid = orientation == "xy" ? second : first;

  using Factor = std::tuple<std::size_t, double, std::size_t, std::vector<std::vector<Degree>>>;
  std::vector<Factor> factors;
  std::size_t cell = 0;
  bool have_cell = false;
  enum class GridOrder { unknown, row_column, column_row };
  GridOrder grid_order = GridOrder::unknown;
  while (std::getline(input, line)) {
    line = trim(std::move(line));
    if (line.empty()) continue;
    if (line.rfind("G,", 0) == 0) {
      const std::size_t first_comma = line.find(',', 2);
      const std::size_t second_comma = line.find(',', first_comma + 1);
      if (first_comma == std::string::npos || second_comma == std::string::npos) {
        throw std::invalid_argument("malformed grid record");
      }
      const std::size_t i = parse_size(line.substr(2, first_comma - 2));
      const std::size_t j = parse_size(line.substr(first_comma + 1, second_comma - first_comma - 1));
      const Degree shown = parse_corner(line.substr(second_comma + 1), ',', "xy");
      const bool row_column = i < second_size && j < first_size &&
                              nearly_equal(shown[0], first[j], pairs[2][0] / 4) &&
                              nearly_equal(shown[1], second[i], pairs[2][1] / 4);
      const bool column_row = i < first_size && j < second_size &&
                              nearly_equal(shown[0], first[i], pairs[2][0] / 4) &&
                              nearly_equal(shown[1], second[j], pairs[2][1] / 4);
      if ((grid_order == GridOrder::row_column && !row_column) ||
          (grid_order == GridOrder::column_row && !column_row) || (!row_column && !column_row)) {
        throw std::invalid_argument("grid coordinate does not match index");
      }
      if (grid_order == GridOrder::unknown && row_column != column_row) {
        grid_order = row_column ? GridOrder::row_column : GridOrder::column_row;
      }
      const bool use_row_column = grid_order != GridOrder::column_row && row_column;
      const std::size_t first_index = use_row_column ? j : i;
      const std::size_t second_index = use_row_column ? i : j;
      cell =
          orientation == "xy" ? second_index * x_grid.size() + first_index : first_index * x_grid.size() + second_index;
      have_cell = true;
      continue;
    }
    fields = split(line, ',');
    if (!have_cell || fields.size() < 2) throw std::invalid_argument("factor without corners or grid cell");
    std::vector<Degree> corners;
    corners.reserve(fields.size() - 1);
    for (std::size_t i = 1; i < fields.size(); ++i) corners.push_back(parse_corner(fields[i], ';', orientation));
    factors.emplace_back(
        cell, parse_double(fields[0]), factors.size(), std::vector<std::vector<Degree>>{std::move(corners)});
  }
  std::stable_sort(factors.begin(), factors.end(), [](const Factor& left, const Factor& right) {
    return std::get<0>(left) < std::get<0>(right);
  });
  const Degree lower{x_grid.front(), y_grid.front()};
  const Degree upper{x_grid.back(), y_grid.back()};
  return {pack_factors(std::move(x_grid), std::move(y_grid), lower, upper, factors), "HNF", true};
}

}  // namespace

std::vector<double> filtered_landscape(const GridResult& result, double theta, std::size_t levels) {
  validate_grid_result(result);
  if (!std::isfinite(theta)) throw std::invalid_argument("theta must be finite");
  if (levels == 0) throw std::invalid_argument("levels must be positive");
  if (result.x_grid.size() < 2 || result.y_grid.size() < 2) {
    throw std::invalid_argument("filtered landscape requires at least two points per grid axis");
  }
  const double step_x = result.x_grid[1] - result.x_grid[0];
  const double step_y = result.y_grid[1] - result.y_grid[0];
  const auto regular = [](const std::vector<double>& grid, double step) {
    if (!(step > 0)) return false;
    for (std::size_t i = 1; i < grid.size(); ++i) {
      const double current = grid[i] - grid[i - 1];
      if (std::abs(current - step) > 1e-8 + 1e-5 * std::abs(step)) return false;
    }
    return true;
  };
  if (!regular(result.x_grid, step_x) || !regular(result.y_grid, step_y)) {
    throw std::invalid_argument("filtered landscape requires regular grids with positive steps");
  }
  if (!std::isfinite(result.x_grid.back() - result.x_grid.front()) ||
      !std::isfinite(result.y_grid.back() - result.y_grid.front())) {
    throw std::invalid_argument("filtered landscape grid span must be finite");
  }

  const std::size_t nx = result.x_grid.size();
  const std::size_t ny = result.y_grid.size();
  const std::size_t num_cells = grid_size(nx, ny);
  if (levels > std::numeric_limits<std::size_t>::max() / num_cells) {
    throw std::length_error("landscape is too large");
  }
  std::vector<double> output(levels * num_cells, 0.0);
  const double direction_slope = step_y / step_x;
  if (!(direction_slope > 0) || !std::isfinite(direction_slope)) {
    throw std::invalid_argument("filtered landscape direction must be finite");
  }
  // A positive length L at diagonal position s is the tent max(0, min(d, L - d)), d = x[p] - x[s], evaluated as
  // half - |half - d|. Each level of each diagonal is the pointwise maximum of its tents, followed by the running
  // minimum over levels; nonpositive lengths contribute nothing.
  const auto tent_value = [](double half, double distance) { return std::max(0.0, half - std::abs(half - distance)); };
  struct Start {
    std::size_t position;
    std::size_t begin;
    std::size_t count;
  };
  struct Tent {
    std::size_t position;
    double length;
    double half;
  };
  std::vector<double> lengths;
  std::vector<double> diagonal_lengths;
  std::vector<Start> starts;
  std::vector<Tent> retained;
  for (std::size_t diagonal = 0; diagonal + 1 < nx + ny; ++diagonal) {
    const std::size_t ix0 = diagonal < nx ? diagonal : 0;
    const std::size_t iy0 = diagonal < nx ? 0 : diagonal + 1 - nx;
    const std::size_t diagonal_size = std::min(nx - ix0, ny - iy0);
    const double* const x = result.x_grid.data() + ix0;
    diagonal_lengths.clear();
    starts.clear();
    for (std::size_t position = 0; position < diagonal_size; ++position) {
      const std::size_t ix = ix0 + position;
      const std::size_t iy = iy0 + position;
      const std::size_t cell = iy * nx + ix;
      if (result.source_offsets[cell] == result.source_offsets[cell + 1]) continue;
      lengths.clear();
      for (std::size_t factor = result.source_offsets[cell]; factor < result.source_offsets[cell + 1]; ++factor) {
        if (result.slopes[factor] < theta) continue;
        for (std::size_t piece = result.staircase_offsets[factor]; piece < result.staircase_offsets[factor + 1];
             ++piece) {
          if (result.corner_offsets[piece] == result.corner_offsets[piece + 1]) continue;
          double length = std::numeric_limits<double>::infinity();
          for (std::size_t corner = result.corner_offsets[piece]; corner < result.corner_offsets[piece + 1]; ++corner) {
            const double dx = result.corners[corner][0] - result.x_grid[ix];
            const double dy = result.corners[corner][1] - result.y_grid[iy];
            const double scaled_dy = dy / direction_slope;
            if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(scaled_dy)) {
              throw std::invalid_argument("filtered landscape arithmetic is not finite");
            }
            length = std::min(length, std::max(dx, scaled_dy));
          }
          lengths.push_back(length);
        }
      }
      if (lengths.empty() || position + 1 == diagonal_size) continue;
      const double step = x[position + 1] - x[position];
      const std::size_t kept = std::min(levels, lengths.size());
      if (kept < lengths.size()) {
        std::partial_sort(lengths.begin(), lengths.begin() + kept, lengths.end(), std::greater<double>());
      } else {
        std::sort(lengths.begin(), lengths.end(), std::greater<double>());
      }
      // At the next grid point the former evaluator dropped a positive tent whose value rounds to zero, which zero
      // marks here, and sampled each selected nonpositive length once, rejecting overflow; those follow the positives.
      std::size_t count = 0;
      for (std::size_t level = 0; level < kept; ++level) {
        const double half = lengths[level] / 2;
        if (lengths[level] > 0) {
          if (tent_value(half, step) > 0) {
            count = level + 1;
          } else {
            lengths[level] = 0;
          }
          continue;
        }
        const double difference = half - step;
        if (!std::isfinite(difference) || !std::isfinite(half - std::abs(difference))) {
          throw std::invalid_argument("filtered landscape arithmetic is not finite");
        }
      }
      if (count == 0) continue;
      starts.push_back({position, diagonal_lengths.size(), count});
      diagonal_lengths.insert(diagonal_lengths.end(), lengths.begin(), lengths.begin() + count);
    }
    for (std::size_t level = 0; !starts.empty(); ++level) {
      // Retained tents have increasing starts, ends, and midpoints, because a tent ending no later than its retained
      // predecessor lies below it. At x, the best falling tent is the last one whose midpoint is at or before x, and
      // the best rising tent is the next one; `falling` counts the former prefix and only moves forward.
      double* const values = output.data() + level * num_cells;
      retained.clear();
      std::size_t falling = 0;
      std::size_t next = 0;
      const auto sweep_to = [&](std::size_t end) {
        for (; next < end && !retained.empty(); ++next) {
          const double here = x[next];
          while (falling < retained.size() &&
                 retained[falling].half - (here - x[retained[falling].position]) <= 0) {
            ++falling;
          }
          double value = 0;
          if (falling > 0) value = tent_value(retained[falling - 1].half, here - x[retained[falling - 1].position]);
          if (falling < retained.size()) {
            value = std::max(value, tent_value(retained[falling].half, here - x[retained[falling].position]));
          } else if (value == 0) {
            retained.clear();
            falling = 0;
          }
          if (value == 0) continue;
          const std::size_t cell = (iy0 + next) * nx + ix0 + next;
          values[cell] = level == 0 ? value : std::min((values - num_cells)[cell], value);
        }
        next = end;
      };
      for (const Start& start : starts) {
        sweep_to(start.position + 1);
        const double length = diagonal_lengths[start.begin + level];
        if (length == 0) continue;
        // Compare ends through the start gap and lengths: absolute ends may overflow or round away short lengths.
        if (!retained.empty() &&
            retained.back().length - length >= x[start.position] - x[retained.back().position]) {
          continue;
        }
        retained.push_back({start.position, length, length / 2});
      }
      sweep_to(diagonal_size);
      starts.erase(std::remove_if(starts.begin(), starts.end(),
                                  [level](const Start& start) { return start.count == level + 1; }),
                   starts.end());
    }
  }
  return output;
}

void write_sky(const GridResult& result,
               const std::string& filename,
               const std::string& version,
               const std::string& orientation) {
  validate_orientation(orientation);
  validate_grid_result(result);
  if (version != "HNF" && version != "HNF1") throw std::invalid_argument("version must be 'HNF' or 'HNF1'");
  if (version == "HNF1") validate_grid_budget(grid_size(result.x_grid.size(), result.y_grid.size()));

  const bool swap = orientation == "yx";
  const auto& first = swap ? result.y_grid : result.x_grid;
  const auto& second = swap ? result.x_grid : result.y_grid;
  double first_step = 0;
  double second_step = 0;
  if (version == "HNF") {
    const auto regular_step = [](const std::vector<double>& grid) {
      if (grid.size() < 2) throw std::invalid_argument("legacy HNF requires at least two points per grid axis");
      const double step = grid[1] - grid[0];
      if (!(step > 0)) throw std::invalid_argument("legacy HNF requires regular grids with positive steps");
      if (!std::isfinite(step)) throw std::invalid_argument("legacy HNF requires regular grids with positive steps");
      for (std::size_t i = 1; i < grid.size(); ++i) {
        if (grid[i] != grid.front() + i * step) {
          throw std::invalid_argument("legacy HNF requires regular grids with positive steps");
        }
      }
      return step;
    };
    first_step = regular_step(first);
    second_step = regular_step(second);
    if (std::adjacent_find(result.corner_offsets.begin(), result.corner_offsets.end()) != result.corner_offsets.end()) {
      throw std::invalid_argument("legacy HNF cannot encode staircases without relation corners; use HNF1");
    }
  }

  AtomicOutput file(filename);
  std::ostream& output = file.stream();
  if (version == "HNF1") {
    output << "HNF1\norientation," << orientation << "\nbounds," << number(result.measure_lower[0]) << ','
           << number(result.measure_lower[1]) << ',' << number(result.measure_upper[0]) << ','
           << number(result.measure_upper[1]) << "\nx";
    for (double value : first) output << ',' << number(value);
    output << "\ny";
    for (double value : second) output << ',' << number(value);
    output << '\n';
    for (std::size_t cell = 0; cell + 1 < result.source_offsets.size(); ++cell) {
      for (std::size_t factor = result.source_offsets[cell]; factor < result.source_offsets[cell + 1]; ++factor) {
        output << "F," << cell << ',' << number(result.slopes[factor]) << ',' << result.factor_group_ids[factor]
               << '\n';
        for (std::size_t piece = result.staircase_offsets[factor]; piece < result.staircase_offsets[factor + 1];
             ++piece) {
          output << 'P';
          for (std::size_t corner = result.corner_offsets[piece]; corner < result.corner_offsets[piece + 1]; ++corner) {
            const Degree shown =
                swap ? Degree{result.corners[corner][1], result.corners[corner][0]} : result.corners[corner];
            output << ",(" << number(shown[0]) << ';' << number(shown[1]) << ')';
          }
          output << '\n';
        }
      }
    }
    output << "END," << result.slopes.size() << ',' << result.staircase_offsets.back() << ',' << result.corners.size()
           << '\n';
  } else {
    output << "HNF\n"
           << first.size() << ',' << second.size() << "\n(" << number(first.front()) << ", " << number(second.front())
           << "),(" << number(first.back()) << ", " << number(second.back()) << "),(" << number(first_step) << ", "
           << number(second_step) << ")\n";
    const std::size_t nx = result.x_grid.size();
    for (std::size_t cell = 0; cell + 1 < result.source_offsets.size(); ++cell) {
      const std::size_t iy = cell / nx;
      const std::size_t ix = cell % nx;
      const std::size_t i = swap ? iy : ix;
      const std::size_t j = swap ? ix : iy;
      const Degree source{result.x_grid[ix], result.y_grid[iy]};
      const Degree shown = swap ? Degree{source[1], source[0]} : source;
      output << "G," << j << ',' << i << ", (" << number(shown[0]) << ", " << number(shown[1]) << ")\n";
      for (std::size_t factor = result.source_offsets[cell]; factor < result.source_offsets[cell + 1]; ++factor) {
        for (std::size_t piece = result.staircase_offsets[factor]; piece < result.staircase_offsets[factor + 1];
             ++piece) {
          output << number(result.slopes[factor]);
          for (std::size_t corner = result.corner_offsets[piece]; corner < result.corner_offsets[piece + 1]; ++corner) {
            const Degree shown_corner =
                swap ? Degree{result.corners[corner][1], result.corners[corner][0]} : result.corners[corner];
            output << ",(" << number(shown_corner[0]) << ';' << number(shown_corner[1]) << ')';
          }
          output << '\n';
        }
      }
    }
  }
  file.commit();
}

SkyFile read_sky(const std::string& filename, const std::string& orientation) {
  validate_orientation(orientation);
  std::ifstream input(filename);
  if (!input) throw std::runtime_error("cannot open sky file: " + filename);
  input.seekg(0, std::ios::end);
  const auto file_end = input.tellg();
  if (file_end < 0 || static_cast<std::uintmax_t>(file_end) > std::numeric_limits<std::size_t>::max()) {
    throw std::length_error("sky file is too large");
  }
  const std::size_t file_size = static_cast<std::size_t>(file_end);
  input.seekg(0);
  std::string header;
  if (!std::getline(input, header)) throw std::invalid_argument("empty sky file");
  header = trim(std::move(header));
  if (header == "HNF1") {
    try {
      return read_hnf1(input, orientation);
    } catch (const std::exception& error) {
      if (std::string(error.what()).rfind("HNF1 orientation", 0) == 0) throw;
      throw std::invalid_argument("Malformed HNF1 sky file");
    }
  }
  if (header == "HNF") {
    try {
      return read_legacy_hnf(input, orientation, file_size);
    } catch (const std::exception&) {
      throw std::invalid_argument("Malformed legacy HNF sky file");
    }
  }
  throw std::invalid_argument("unrecognized sky format");
}

}  // namespace hnf
