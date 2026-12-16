#pragma once

#ifndef HNF_AT_HEADER_HPP
#define HNF_AT_HEADER_HPP

#include "uni_b1.hpp"

namespace hnf {

using HN_factors = vec<Uni_B1>;

struct slope_comparator{
    bool operator()(const Uni_B1& X, const Uni_B1& Y) const noexcept;
};

HN_factors split_into_intervals(Uni_B1& stable_module);

HN_factors sort_merge(vec<HN_factors>& factors_from_indecomp);
HN_factors k_merge(vec<HN_factors>& sorted_lists);

void recalculate_slopes(HN_factors& composition_factors);

Uni_B1 find_scss_bruteforce(const R2Mat& X,
        vec<vec<vec<SparseMatrix<int>>>>& subspaces,
        R2Mat& max_subspace,
        const pair<r2degree>& bounds,
        std::size_t max_rank = 7);

void skyscraper_invariant(const R2Mat& input,
    vec<HN_factors>& result,
    vec<vec<vec<SparseMatrix<int>>>>& subspaces,
    const pair<r2degree>& bounds,
    std::size_t max_rank = 7);

inline void skyscraper_invariant(const R2PModule& input,
    vec<HN_factors>& result,
    vec<vec<vec<SparseMatrix<int>>>>& subspaces,
    const pair<r2degree>& bounds, std::size_t max_rank = 7) {
    skyscraper_invariant(input.presentation(), result, subspaces, bounds, max_rank);
}

template<class Matrix, std::enable_if_t<is_adapted_matrix<Matrix>::value, int> = 0>
void skyscraper_invariant(const Matrix& input,
    vec<HN_factors>& result,
    vec<vec<vec<SparseMatrix<int>>>>& subspaces,
    const pair<r2degree>& bounds, std::size_t max_rank = 7) {
    auto working = editable_presentation(input);
    skyscraper_invariant(working, result, subspaces, bounds, max_rank);
}

template<class Matrix, std::enable_if_t<is_adapted_matrix<Matrix>::value, int> = 0>
void skyscraper_invariant(const Module<Matrix>& input,
    vec<HN_factors>& result,
    vec<vec<vec<SparseMatrix<int>>>>& subspaces,
    const pair<r2degree>& bounds, std::size_t max_rank = 7) {
    skyscraper_invariant(input.presentation(), result, subspaces, bounds, max_rank);
}

template<typename Container>
vec<HN_factors> skyscraper_invariant_sum(Container& summands,
        vec<vec<vec<SparseMatrix<int>>>>& subspaces,
        const pair<r2degree>& bounds) {
    vec<HN_factors> result;
    for(auto& summand : summands){
        auto&& X = module_presentation(summand);
        skyscraper_invariant(X, result, subspaces, bounds);
    }
    return result;
}

template<typename Container>
void skyscraper_invariant_sum_append(Container& summands, 
        vec<HN_factors> & result,
        vec<vec<vec<SparseMatrix<int>>>>& subspaces,
        const pair<r2degree>& bounds) {
    for(auto& summand : summands){
        auto&& X = module_presentation(summand);
        require_two_parameters(X);
        if(X.get_num_rows() == 0){
            continue;
        } else if(X.get_num_rows() == 1){
            if(X.get_num_cols() == 1){
                std::cout << "  Warning, found an unbounded module after computing the resolution." << std::endl;
            }
            Uni_B1 res(X);
            res.slope_value = res.slope(bounds);
            if(res.d1.get_num_cols() == 1){
                std::cout << "  Warning, found an unbounded module after computing the resolution." << std::endl;
            }
            vec<Uni_B1> single_factor = vec<Uni_B1>{res};
            result.push_back(single_factor);
        } else {
            skyscraper_invariant(X, result, subspaces, bounds);
        }
    }
}



} // namespace hnf

#endif // HNF_AT_HEADER_HPP
