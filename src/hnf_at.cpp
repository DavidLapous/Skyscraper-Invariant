#include "hnf_at.hpp"

#include <set>

namespace hnf {

namespace {
std::size_t f2_grassmannian_size(std::size_t rank, std::size_t dimension) {
    std::vector<std::size_t> counts(dimension + 1);
    counts[0] = 1;
    for (std::size_t n = 1; n <= rank; ++n) {
        for (std::size_t k = std::min(n, dimension); k > 0; --k) {
            counts[k] += (std::size_t{1} << (n - k)) * counts[k - 1];
        }
    }
    return counts[dimension];
}

bool is_canonical_f2_subspace(const SparseMatrix<int>& matrix, std::size_t rank, std::size_t dimension) {
    if (matrix.get_num_rows() != static_cast<int>(rank) ||
        matrix.get_num_cols() != static_cast<int>(dimension) || matrix.data.size() != dimension) return false;
    std::vector<int> pivots;
    pivots.reserve(dimension);
    for (const auto& column : matrix.data) {
        if (column.empty() || !std::is_sorted(column.begin(), column.end()) ||
            std::adjacent_find(column.begin(), column.end()) != column.end() || column.front() < 0 ||
            static_cast<std::size_t>(column.back()) >= rank || (!pivots.empty() && column.front() <= pivots.back())) {
            return false;
        }
        pivots.push_back(column.front());
    }
    std::vector<bool> is_pivot(rank);
    for (int pivot : pivots) is_pivot[pivot] = true;
    for (std::size_t column = 0; column < dimension; ++column) {
        for (auto entry = matrix.data[column].begin() + 1; entry != matrix.data[column].end(); ++entry) {
            if (*entry <= pivots[column] || is_pivot[*entry]) return false;
        }
    }
    return true;
}

// Boundary check for caller-owned caches, which callers may mutate between calls.
bool has_complete_f2_cache(const F2Subspaces& subspaces, std::size_t rank) {
    if (subspaces.size() < rank || subspaces[rank - 1].size() != rank + 1) return false;
    for (std::size_t dimension = 0; dimension <= rank; ++dimension) {
        if (subspaces[rank - 1][dimension].size() != f2_grassmannian_size(rank, dimension)) return false;
        std::set<vec<vec<int>>> seen;
        for (const auto& matrix : subspaces[rank - 1][dimension]) {
            if (!is_canonical_f2_subspace(matrix, rank, dimension) || !seen.insert(matrix.data).second) return false;
        }
    }
    return true;
}

bool has_complete_f2_cache_through(const F2Subspaces& subspaces, std::size_t rank) {
    for (std::size_t current = 1; current <= rank; ++current) {
        if (!has_complete_f2_cache(subspaces, current)) return false;
    }
    return true;
}

// Owns complete canonical Grassmannians for ranks 1..size(). Only
// enumerate_f2_subspaces fills it, so the internal search never revalidates.
class F2Cache {
public:
    explicit F2Cache(std::size_t max_rank) : max_rank_(max_rank) {}

    const F2Subspaces& through(std::size_t rank) {
        if (rank > 1 && spaces_.size() < rank) spaces_ = enumerate_f2_subspaces(rank, max_rank_);
        return spaces_;
    }

private:
    std::size_t max_rank_;
    F2Subspaces spaces_;
};
}  // namespace

HN_factors split_into_intervals(Uni_B1& stable_module){
    R2Mat pres = stable_module.d1;
    HN_factors intervals;
    double slope = stable_module.slope_value;
    
    while(pres.get_num_rows() > 0){
        R2Mat subspace = graded_subspace(pres, SparseMatrix<int>(1, pres.get_num_rows(), array<int>{{0}}));
        R2Mat submodule_pres = pres.submodule_generated_by(subspace);
        submodule_pres.minimize();
        intervals.emplace_back(Uni_B1(submodule_pres));
        intervals.back().slope_value = slope;
        pres.quotient_by(subspace);
    }
    
    return intervals;
}

vec<Uni_B1> sort_merge(vec<HN_factors>& factors_from_indecomp){
    vec<Uni_B1> result;
    for(auto& factors : factors_from_indecomp){
        for(auto& factor : factors){
            result.push_back(std::move(factor));
        }
    }
    std::sort(result.begin(), result.end(), slope_comparator());
    return result;
}

vec<Uni_B1>  k_merge(vec<vec<Uni_B1>>& factors_from_indecomp){
    for(auto& factors : factors_from_indecomp){
        for(auto& factor : factors){
            if(factor.slope_value == 0){
                throw std::domain_error("HN factor has zero slope");
            }
        }
    }
    vec<Uni_B1> result;
    // Max-heap: pair of (slope_value, vector_index)
    auto comp = [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        return a.first < b.first;
    };
    std::priority_queue<std::pair<double, int>, 
                       vec<std::pair<double, int>>, 
                       decltype(comp)> pq(comp);
    
    // Track current position in each vector
    vec<int> indices(factors_from_indecomp.size(), 0);
    
    // Initialize heap with slope_value of first element in each vector
    for (size_t i = 0; i < factors_from_indecomp.size(); ++i) {
        if (!factors_from_indecomp[i].empty()) {
            pq.push({factors_from_indecomp[i][0].slope_value, static_cast<int>(i)});
        }
    }
    
    // Extract max, move object, advance that vector
    while (!pq.empty()) {
        auto [slope_value, vec_idx] = pq.top();
        pq.pop();
        
        result.push_back(std::move(factors_from_indecomp[vec_idx][indices[vec_idx]]));
        indices[vec_idx]++;
        
        if (indices[vec_idx] < factors_from_indecomp[vec_idx].size()) {
            pq.push({factors_from_indecomp[vec_idx][indices[vec_idx]].slope_value, vec_idx});
        }
    }
    return result;
}


void recalculate_slopes(HN_factors& composition_factors) {
    if(composition_factors.empty()){
        return;
    }
    double last_slope = composition_factors.front().slope_value;
    int aggregated_dimension = composition_factors.front().d1.get_num_rows();
    for(size_t i = 1; i < composition_factors.size(); i++){
        double current_slope = composition_factors[i].slope_value;
        int current_dimension = composition_factors[i].d1.get_num_rows();
        double area_last = static_cast<double>(aggregated_dimension) / last_slope; 
        double area_current = static_cast<double>(current_dimension) / current_slope;
        double total_area = area_last + area_current;
        double new_slope = static_cast<double>(aggregated_dimension + current_dimension) / total_area;
        composition_factors[i].slope_value = new_slope;
        last_slope = new_slope;
        aggregated_dimension += current_dimension;
    }
}

bool slope_comparator::operator()(const Uni_B1& X, const Uni_B1& Y) const noexcept {
    return X.slope_value > Y.slope_value;
}
// Entries are complete and canonical: validated at the public boundary or
// enumerated by F2Cache, so each has X's rank and a nonzero dimension.
void find_scss_of_dim(const R2Mat& X,
    const vec<SparseMatrix<int>>& grassmanian,
    Uni_B1& scss,
    R2Mat& max_subspace,
    const pair<r2degree>& bounds) {
    for(const auto& ungraded_subspace : grassmanian){
        R2Mat subspace = graded_subspace(X, ungraded_subspace);
        R2Mat submodule_pres = X.submodule_generated_by(subspace);
        submodule_pres.minimize();
        Uni_B1 res(submodule_pres);
        res.slope_value = res.slope(bounds);
        if(res.slope_value > scss.slope_value ||
           (res.slope_value == scss.slope_value && res.d1.get_num_rows() > scss.d1.get_num_rows())){
            scss = std::move(res);
            max_subspace = std::move(subspace);
        }
    }
}

namespace {
Uni_B1 seed_scss(const R2Mat& X, const pair<r2degree>& bounds) {
    Uni_B1 scss(X);
    scss.slope_value = scss.slope(bounds);
    return scss;
}

// The seed already scores the ambient space, so only proper nonzero subspaces remain.
void search_proper_subspaces(const R2Mat& X, const F2Subspaces& complete, Uni_B1& scss,
                             R2Mat& max_subspace, const pair<r2degree>& bounds) {
    const std::size_t k = X.get_num_rows();
    for (std::size_t i = 1; i < k; ++i) find_scss_of_dim(X, complete[k - 1][i], scss, max_subspace, bounds);
}

// Requires a complete canonical cache through input's rank when that rank exceeds one.
void skyscraper_invariant_impl(const R2Mat& input,
    vec<HN_factors>& result,
    const F2Subspaces& complete,
    const pair<r2degree>& bounds) {
    if(input.get_num_rows() ==1 ){
        // Build locally so a throwing slope leaves the caller's result untouched.
        HN_factors group;
        group.emplace_back(seed_scss(input, bounds));
        result.push_back(std::move(group));
        return;
    }
    R2Mat X = input;
    result.emplace_back( HN_factors() );
    result.reserve(X.get_num_rows());
    while(X.get_num_rows() > 0){
        R2Mat subspace;
        Uni_B1 scss = seed_scss(X, bounds);
        search_proper_subspaces(X, complete, scss, subspace, bounds);
        result.back().push_back(std::move(scss));
        if(result.back().back().d1.get_num_rows() == X.get_num_rows()){
            break;
        } else {
            X.quotient_by(subspace);
        }
    }
}
}  // namespace

Uni_B1 find_scss_bruteforce(const R2Mat& X, F2Subspaces& subspaces, R2Mat& max_subspace,
                            const pair<r2degree>& bounds, std::size_t max_rank) {
    const std::size_t k = X.get_num_rows();
    if (k > max_rank) {
        throw std::length_error("ambient rank exceeds configured max_rank");
    }
    Uni_B1 scss = seed_scss(X, bounds);
    if (k > 1 && !has_complete_f2_cache(subspaces, k)) subspaces = enumerate_f2_subspaces(k, max_rank);
    search_proper_subspaces(X, subspaces, scss, max_subspace, bounds);
    return scss;
}

void skyscraper_invariant(const R2Mat& input, vec<HN_factors>& result, F2Subspaces& subspaces,
                          const pair<r2degree>& bounds, std::size_t max_rank) {
    const std::size_t rank = input.get_num_rows();
    if (rank > max_rank) {
        throw std::length_error("ambient rank exceeds configured max_rank");
    }
    require_two_parameters(input);
    if (rank > 1 && !has_complete_f2_cache_through(subspaces, rank)) {
        subspaces = enumerate_f2_subspaces(rank, max_rank);
    }
    skyscraper_invariant_impl(input, result, subspaces, bounds);
}

GridResult fixed_grid_invariant(const std::vector<Presentation>& sources,
                                const std::vector<double>& x_grid, const std::vector<double>& y_grid,
                                const Degree& lower, const Degree& upper, std::size_t max_rank) {
    if (x_grid.empty() || y_grid.empty() ||
        !std::is_sorted(x_grid.begin(), x_grid.end()) || !std::is_sorted(y_grid.begin(), y_grid.end())) {
        throw std::invalid_argument("caller grids must be nonempty and sorted");
    }
    normalized_support_area({{}}, lower, upper);  // validate rectangle
    GridResult output;
    output.x_grid = x_grid;
    output.y_grid = y_grid;
    output.measure_lower = lower;
    output.measure_upper = upper;
    output.rank_cap = max_rank;
    output.source_offsets.push_back(0);
    output.staircase_offsets.push_back(0);
    output.corner_offsets.push_back(0);
    F2Cache subspaces(max_rank);
    const auto append_corners = [&output](const R2Mat& piece) {
        for (int column = 0; column < piece.get_num_cols(); ++column) {
            output.corners.push_back(piece.real_col_degree(column));
        }
        output.corner_offsets.push_back(output.corners.size());
    };
    for (double y : y_grid) {
        if (!std::isfinite(y)) throw std::invalid_argument("grid coordinates must be finite");
        for (double x : x_grid) {
            if (!std::isfinite(x)) throw std::invalid_argument("grid coordinates must be finite");
            struct PackedFactor { Uni_B1 factor; std::size_t group; std::size_t order; };
            std::vector<PackedFactor> factors;
            std::size_t group = 0;
            std::size_t order = 0;
            for (const auto& source : sources) {
                auto induced = source.submodule_generated_at({x, y});
                output.max_induced_rank = std::max(output.max_induced_rank,
                                                   static_cast<std::size_t>(induced.get_num_rows()));
                if (static_cast<std::size_t>(induced.get_num_rows()) > max_rank) {
                    throw std::length_error("induced rank exceeds configured max_rank");
                }
                if (induced.get_num_rows() > 0) {
                    vec<HN_factors> groups;
                    skyscraper_invariant_impl(induced, groups, subspaces.through(induced.get_num_rows()),
                                              {lower, upper});
                    for (auto& local_group : groups) {
                        for (auto& factor : local_group) {
                            factors.push_back({std::move(factor), group, order++});
                        }
                        ++group;
                    }
                }
            }
            std::stable_sort(factors.begin(), factors.end(), [](const auto& a, const auto& b) {
                if (a.factor.slope_value != b.factor.slope_value) return a.factor.slope_value > b.factor.slope_value;
                if (a.group != b.group) return a.group < b.group;
                return a.order < b.order;
            });
            for (auto& item : factors) {
                output.slopes.push_back(item.factor.slope_value);
                output.factor_ranks.push_back(item.factor.d1.get_num_rows());
                output.factor_group_ids.push_back(item.group);
                if (item.factor.d1.get_num_rows() == 1) {
                    append_corners(item.factor.d1);
                } else {
                    for (const auto& piece : split_into_intervals(item.factor)) append_corners(piece.d1);
                }
                output.staircase_offsets.push_back(output.corner_offsets.size() - 1);
            }
            output.source_offsets.push_back(output.slopes.size());
        }
    }
    return output;
}


} // namespace hnf
