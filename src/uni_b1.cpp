#include "uni_b1.hpp"

namespace hnf {

namespace {
void require_sorted_degrees(const R2Mat& matrix) {
    if (!std::is_sorted(matrix.col_degrees.begin(), matrix.col_degrees.end(),
                        Degree_traits<graded_linalg::base_degree<R2Mat>>::lex_lambda())) {
        throw std::invalid_argument("column degrees must be lexicographically sorted");
    }
}

void require_degree_in_rectangle(const r2degree& degree, const pair<r2degree>& bounds) {
    if (!Degree_traits<r2degree>::smaller_equal(bounds.first, degree) ||
        !Degree_traits<r2degree>::smaller_equal(degree, bounds.second)) {
        throw std::invalid_argument("degree lies outside support rectangle");
    }
}
}  // namespace

Uni_B1::Uni_B1(R2Mat&& d1_, bool is_minimal)
    : Uni_B1(static_cast<const R2Mat&>(d1_), is_minimal) {}

Uni_B1::Uni_B1(const R2Mat& d1_, bool /*is_minimal*/) : d1(d1_) {
    require_two_parameters(d1);
    auto kernel_source = d1;
    d2 = kernel_source.graded_kernel();
}

Uni_B1::Uni_B1(const R2PModule& module, bool is_minimal) {
    require_two_parameters(module.presentation());
    if (module.proj_res_.size() > 1) {
        d1 = module.presentation();
        d2 = module.proj_res_[1];
    } else {
        const Uni_B1 resolution(module.presentation(), is_minimal);
        d1 = resolution.d1;
        d2 = resolution.d2;
    }
}


double Uni_B1::area() const {
    auto [min, max] = geometry_bounds(d1);
    double base_area = d1.get_num_rows()*(max[0] - min[0]) * (max[1] - min[1]);
    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        base_area -= (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    for(int column = 0; column < d2.get_num_cols(); ++column){
        const auto degree = real_col_degree(d2, column);
        base_area += (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    return base_area;
}


double Uni_B1::area(const r2degree& bound) const {
    auto [min, max] = geometry_bounds(d1);
    max = bound;
    double base_area = d1.get_num_rows()*(max[0] - min[0]) * (max[1] - min[1]);
    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        base_area -= (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    for(int column = 0; column < d2.get_num_cols(); ++column){
        const auto degree = real_col_degree(d2, column);
        base_area += (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    return base_area;
}

double Uni_B1::area(const pair<r2degree>& bounds) const {
    return normalized_support_area({d1.real_row_degrees(), d1.real_col_degrees(), d2.real_col_degrees()},
                                   bounds.first, bounds.second);
}


double Uni_B1::area_unbounded(const pair<r2degree>& bounds) const {
    auto [min, max] = geometry_bounds(d1);
    max = bounds.second;
    if (d1.row_degrees.empty() || max[0] < min[0] || max[1] < min[1] || min != real_row_degree(d1, 0)) {
        throw std::invalid_argument("malformed resolution or bounds");
    }
    r2degree range = bounds.second-bounds.first;
    double range_area = range[0] * range[1];
    double base_area = d1.get_num_rows()*(max[0] - min[0])*(max[1] - min[1]);
    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        require_degree_in_rectangle(degree, {min, max});
        base_area -= (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    for(int column = 0; column < d2.get_num_cols(); ++column){
        const auto degree = real_col_degree(d2, column);
        require_degree_in_rectangle(degree, {min, max});
        base_area += (max[0] - degree[0]) * (max[1] - degree[1]);
    }
    double normalised_area = base_area/range_area;
    return normalised_area;
}

void Uni_B1::compute_area_polynomial(const pair<r2degree>& bounds) {

    int num_rows = d1.get_num_rows();
    r2degree range = bounds.second-bounds.first;
    double range_area = range[0] * range[1];

    area_polynomial.fill(0.0);
    area_polynomial[0] = this->area(bounds);
    area_polynomial[1] += num_rows * real_row_degree(d1, 0)[1];
    area_polynomial[2] += num_rows * real_row_degree(d1, 0)[0];
    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        if(degree[0] == real_row_degree(d1, 0)[0]){
            area_polynomial[1] -= degree[1];
        }
        if(degree[1] == real_row_degree(d1, 0)[1]){
            area_polynomial[2] -= degree[0];
        }
    }
    for(int i = 1; i < 3; i++){
        area_polynomial[i] /= range_area;
    }

}

void Uni_B1::compute_area_polynomial_unbounded(const pair<r2degree>& bounds) {
    int num_rows = d1.get_num_rows();
    require_sorted_degrees(d1);
    if (d1.row_degrees.empty()) throw std::invalid_argument("resolution has no generator degrees");
    bool test = true;

    r2degree range = bounds.second-bounds.first;
    double range_area = range[0] * range[1];

    const r2degree gen_degree = real_row_degree(d1, 0);
    area_polynomial.fill(0.0);

    r2degree gen_vector = bounds.second - gen_degree;
    area_polynomial[0] += num_rows * gen_vector[0] * gen_vector[1];
    area_polynomial[1] -= num_rows * gen_vector[1];
    area_polynomial[2] -= num_rows * gen_vector[0];

    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        require_degree_in_rectangle(degree, bounds);
        r2degree rel_vector = bounds.second - degree;
        area_polynomial[0] -= rel_vector[0]* rel_vector[1];
    }

    for(int column = 0; column < d1.get_num_cols(); ++column){
        const auto degree = real_col_degree(d1, column);
        if(degree[0] == gen_degree[0]){
            require_degree_in_rectangle(degree, bounds);
            area_polynomial[1] += (bounds.second[1] - degree[1]);
            if( area_polynomial[1] > 0){
                throw std::domain_error("invalid positive x coefficient in area polynomial");
            }
        }
        if(degree[1] == gen_degree[1]){
            require_degree_in_rectangle(degree, bounds);
            area_polynomial[2] += (bounds.second[0] - degree[0]);
            if( test && area_polynomial[2] > 0){
                throw std::domain_error("invalid positive y coefficient in area polynomial");
            }
        }
    }

    for(int column = 0; column < d2.get_num_cols(); ++column){
        const auto degree = real_col_degree(d2, column);
        require_degree_in_rectangle(degree, bounds);
        r2degree rel_vector = bounds.second - degree;
        area_polynomial[0] += rel_vector[0]* rel_vector[1];
    }
    for(int i = 0; i < 3; i++){
        area_polynomial[i] /= range_area;
    }
}

double Uni_B1::evaluate_area_polynomial(r2degree d, const pair<r2degree>& bounds) {
    double range_area = (bounds.second[0] - bounds.first[0]) * (bounds.second[1] - bounds.first[1]);
    double& x = d[0];
    double& y = d[1];
    return area_polynomial[0] + area_polynomial[1]*x + area_polynomial[2]*y + x*y/range_area;
}

double Uni_B1::evaluate_slope_polynomial(r2degree d, const pair<r2degree>& bounds) {
    double range_area = (bounds.second[0] - bounds.first[0]) * (bounds.second[1] - bounds.first[1]);
    double& x = d[0];
    double& y = d[1];
    double k = this->d1.get_num_rows();
    return k / (area_polynomial[0] + area_polynomial[1]*x + area_polynomial[2]*y + x*y/range_area);
}


double Uni_B1::slope() const {
    double area = this->area();
    if(!std::isfinite(area) || area <= 0) throw std::domain_error("slope requires positive finite support area");
    double slope_value = (static_cast<double>(d1.get_num_rows())/area);
    return slope_value;
}


double Uni_B1::slope(const r2degree& bound) const {
    double area = this->area(bound);
    if(!std::isfinite(area) || area <= 0) throw std::domain_error("slope requires positive finite support area");
    double slope_value = (static_cast<double>(d1.get_num_rows())/area);
    return slope_value;
}


double Uni_B1::slope(const pair<r2degree>& bounds) const {
    double area = this->area(bounds);
    if(!std::isfinite(area) || area <= 0){
        throw std::domain_error("slope requires positive finite support area");
    }
    double slope_value = (static_cast<double>(d1.get_num_rows())/area);
    return slope_value;
}

void Uni_B1::compute_slope(const pair<r2degree>& bounds){
    slope_value = this->slope(bounds);
}

} // namespace hnf
