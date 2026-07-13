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

bool has_complete_f2_cache(const F2Subspaces& subspaces, std::size_t rank, bool validate_entries) {
    if (subspaces.size() < rank || subspaces[rank - 1].size() != rank + 1) return false;
    for (std::size_t dimension = 0; dimension <= rank; ++dimension) {
        if (subspaces[rank - 1][dimension].size() != f2_grassmannian_size(rank, dimension)) return false;
        if (!validate_entries) continue;
        std::set<vec<vec<int>>> seen;
        for (const auto& matrix : subspaces[rank - 1][dimension]) {
            if (!is_canonical_f2_subspace(matrix, rank, dimension) || !seen.insert(matrix.data).second) return false;
        }
    }
    return true;
}

bool has_complete_f2_cache_through(const F2Subspaces& subspaces, std::size_t rank, bool validate_entries) {
    for (std::size_t current = 1; current <= rank; ++current) {
        if (!has_complete_f2_cache(subspaces, current, validate_entries)) return false;
    }
    return true;
}
}  // namespace

HN_factors split_into_intervals(Uni_B1& stable_module){
    R2Mat pres = stable_module.d1;
    HN_factors intervals;
    double slope = stable_module.slope_value;
    
    while(pres.get_num_rows() > 0){
        R2Mat subspace = R2Mat(1, pres.get_num_rows());
        subspace.data = {{0}};
        subspace.row_degrees = pres.row_degrees;
        subspace.col_degrees = vec<r2degree>(1, pres.row_degrees[0]);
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
vec<Uni_B1> get_slopes_at_dim(const R2Mat& X,
    vec<SparseMatrix<int>>& grassmanian,
    Uni_B1& scss,
    R2Mat& max_subspace,
    const pair<r2degree>& bounds) {
    vec<Uni_B1> submodules;
    for(auto ungraded_subspace : grassmanian){
        int num_gens = ungraded_subspace.get_num_cols();
        if(num_gens == 0){
            continue;
        }
        R2Mat subspace = R2Mat(ungraded_subspace);
        subspace.row_degrees = X.row_degrees;
        subspace.col_degrees = vec<r2degree>(num_gens, X.row_degrees[0]);
        if (subspace.get_num_rows() != X.get_num_rows() || subspace.get_num_cols() != num_gens) {
            throw std::logic_error("malformed enumerated F2 subspace");
        }
        R2Mat submodule_pres = X.submodule_generated_by(subspace);
        submodule_pres.minimize();
        submodules.emplace_back(Uni_B1(submodule_pres));
        submodules.back().slope_value = submodules.back().slope(bounds);
        if(submodules.back().slope_value > scss.slope_value){
            scss = submodules.back();
            max_subspace = subspace;
        }
    }
    return submodules;
}

void find_scss_of_dim(const R2Mat& X,
    vec<SparseMatrix<int>>& grassmanian,
    Uni_B1& scss,
    R2Mat& max_subspace,
    const pair<r2degree>& bounds) {
    for(auto ungraded_subspace : grassmanian){
        int num_gens = ungraded_subspace.get_num_cols();
        if(num_gens == 0){
            continue;
        }
        R2Mat subspace = R2Mat(ungraded_subspace);
        subspace.row_degrees = X.row_degrees;
        subspace.col_degrees = vec<r2degree>(num_gens, X.row_degrees[0]);
        if (subspace.get_num_rows() != X.get_num_rows() || subspace.get_num_cols() != num_gens) {
            throw std::logic_error("malformed enumerated F2 subspace");
        }
        R2Mat submodule_pres = X.submodule_generated_by(subspace);
        submodule_pres.minimize();
        Uni_B1 res(submodule_pres);
        res.slope_value = res.slope(bounds);
        const double tolerance = 1e-12 * std::max({1.0, std::abs(res.slope_value), std::abs(scss.slope_value)});
        if(res.slope_value > scss.slope_value + tolerance ||
           (std::abs(res.slope_value - scss.slope_value) <= tolerance &&
            res.d1.get_num_rows() > scss.d1.get_num_rows())){
            scss = res;
            max_subspace = subspace;
        }
    }
}

namespace {
Uni_B1 find_scss_bruteforce_impl(const R2Mat& X,
        vec<vec<vec<SparseMatrix<int>>>>& subspaces,
        R2Mat& max_subspace,
        const pair<r2degree>& bounds,
        std::size_t max_rank,
        bool trusted_cache) {
    int k = X.get_num_rows();
    if (static_cast<std::size_t>(k) > max_rank) {
        throw std::length_error("ambient rank exceeds configured max_rank");
    }
    Uni_B1 scss = Uni_B1(X);
    scss.slope_value = scss.slope(bounds);
    if(k == 1){
        // Nothing to do?
    } else {
        if (!has_complete_f2_cache(subspaces, k, !trusted_cache)) subspaces = enumerate_f2_subspaces(k, max_rank);
        for(size_t i = 1; i < subspaces[k-1].size(); i++){
            auto& grassmanian = subspaces[k-1][i];
            find_scss_of_dim(X, grassmanian, scss, max_subspace, bounds);
        }
    }
    return scss;
}

void skyscraper_invariant_impl(const R2Mat& input,
    vec<HN_factors>& result,
    vec<vec<vec<SparseMatrix<int>>>>& subspaces,
    const pair<r2degree>& bounds,
    std::size_t max_rank,
    bool trusted_cache) {
    if (static_cast<std::size_t>(input.get_num_rows()) > max_rank) {
        throw std::length_error("ambient rank exceeds configured max_rank");
    }
    
    R2Mat X = input;

    if (X.get_num_rows() > 1 &&
        !has_complete_f2_cache_through(subspaces, X.get_num_rows(), !trusted_cache)) {
        subspaces = enumerate_f2_subspaces(X.get_num_rows(), max_rank);
    }

    if(X.get_num_rows() ==1 ){
        Uni_B1 res(X);
        res.slope_value = res.slope(bounds);
        vec<Uni_B1> single_factor = vec<Uni_B1>{res};
        result.push_back(single_factor);
        return;
    }
    result.emplace_back( HN_factors() );
    result.reserve(X.get_num_rows());
    while(X.get_num_rows() > 0){
        R2Mat subspace;
        result.back().emplace_back(find_scss_bruteforce_impl(X, subspaces, subspace, bounds, max_rank, true));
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
    return find_scss_bruteforce_impl(X, subspaces, max_subspace, bounds, max_rank, false);
}

void skyscraper_invariant(const R2Mat& input, vec<HN_factors>& result, F2Subspaces& subspaces,
                          const pair<r2degree>& bounds, std::size_t max_rank) {
    skyscraper_invariant_impl(input, result, subspaces, bounds, max_rank, false);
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
    F2Subspaces subspaces;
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
                    skyscraper_invariant_impl(induced, groups, subspaces, {lower, upper}, max_rank, true);
                    for (const auto& local_group : groups) {
                        for (const auto& factor : local_group) {
                            factors.push_back({factor, group, order++});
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
                auto pieces = item.factor.d1.get_num_rows() == 1
                                  ? HN_factors{item.factor}
                                  : split_into_intervals(item.factor);
                for (const auto& piece : pieces) {
                    output.corners.insert(output.corners.end(), piece.d1.col_degrees.begin(), piece.d1.col_degrees.end());
                    output.corner_offsets.push_back(output.corners.size());
                }
                output.staircase_offsets.push_back(output.corner_offsets.size() - 1);
            }
            output.source_offsets.push_back(output.slopes.size());
        }
    }
    return output;
}


} // namespace hnf
