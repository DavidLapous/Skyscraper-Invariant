#include "uni_b1.hpp"

namespace hnf {

namespace {
void require_sorted_degrees(const R2Mat& matrix) {
    if (!std::is_sorted(matrix.col_degrees.begin(), matrix.col_degrees.end(), Degree_traits<r2degree>::lex_lambda())) {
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
    : R2Resolution<int>(std::move(d1_)) {
    if(is_minimal && d1.get_num_rows() == 1){
        require_sorted_degrees(d1);
        if (d1.col_degrees.empty()) throw std::invalid_argument("minimal rank-one presentation has no relations");
        d2 = R2Mat(d1.get_num_cols()-1, d1.get_num_cols());
        d2.data = vec< vec<int> >(d1.get_num_cols()-1);
        d2.row_degrees = d1.col_degrees;
        d2.col_degrees = vec<r2degree>(d1.get_num_cols()-1);
        r2degree last_degree = d1.col_degrees[0];
        for(int i = 1; i < d1.get_num_cols(); i++){
            r2degree join = Degree_traits<r2degree>::join(last_degree, d1.col_degrees[i]);
            d2.data[i] = {i -1, i};
            d2.col_degrees[i] = join;
            last_degree = d1.col_degrees[i];
        }
    } else {
        auto d1_copy = d1;
        d2 = d1_copy.graded_kernel();
    }
}


Uni_B1::Uni_B1(const R2Mat& d1_, bool is_minimal)
    : R2Resolution<int>(d1_) {
    if(is_minimal && d1.get_num_rows() == 1){
        require_sorted_degrees(d1);
        if (d1.col_degrees.empty()) throw std::invalid_argument("minimal rank-one presentation has no relations");
        d2 = R2Mat(d1.get_num_cols()-1, d1.get_num_cols());
        d2.data = vec< vec<int> >(d1.get_num_cols()-1);
        d2.row_degrees = d1.col_degrees;
        d2.col_degrees = vec<r2degree>(d1.get_num_cols()-1);
        r2degree last_degree = d1.col_degrees[0];
        for(int i = 1; i < d1.get_num_cols(); i++){
            r2degree join = Degree_traits<r2degree>::join(last_degree, d1.col_degrees[i]);
            d2.data[i] = {i -1, i};
            d2.col_degrees[i] = join;
            last_degree = d1.col_degrees[i];
        }
    } else {
        auto d1_copy = d1;
        d2 = d1_copy.graded_kernel();
    }
}


double Uni_B1::area() const {
    auto [min, max] = d1.bounding_box();
    double base_area = d1.get_num_rows()*(max.first - min.first) * (max.second - min.second);
    for(const auto& degree : d1.col_degrees){
        base_area -= (max.first - degree.first) * (max.second - degree.second);
    }
    for(const auto& degree : d2.col_degrees){
        base_area += (max.first - degree.first) * (max.second - degree.second);
    }
    return base_area;
}


double Uni_B1::area(const r2degree& bound) const {
    auto [min, max] = d1.bounding_box();
    max = bound;
    double base_area = d1.get_num_rows()*(max.first - min.first) * (max.second - min.second);
    for(const auto& degree : d1.col_degrees){
        base_area -= (max.first - degree.first) * (max.second - degree.second);
    }
    for(const auto& degree : d2.col_degrees){
        base_area += (max.first - degree.first) * (max.second - degree.second);
    }
    return base_area;
}

double Uni_B1::area(const pair<r2degree>& bounds) const {
    return normalized_support_area({d1.row_degrees, d1.col_degrees, d2.col_degrees}, bounds.first, bounds.second);
}


double Uni_B1::area_unbounded(const pair<r2degree>& bounds) const {
    auto [min, max] = d1.bounding_box();
    max = bounds.second;
    if (d1.row_degrees.empty() || max.first < min.first || max.second < min.second || min != d1.row_degrees[0]) {
        throw std::invalid_argument("malformed resolution or bounds");
    }
    r2degree range = bounds.second-bounds.first;
    double range_area = range.first * range.second;
    double base_area = d1.get_num_rows()*(max.first - min.first)*(max.second - min.second);
    for(const auto& degree : d1.col_degrees){
        require_degree_in_rectangle(degree, {min, max});
        base_area -= (max.first - degree.first) * (max.second - degree.second);
    }
    for(const auto& degree : d2.col_degrees){
        require_degree_in_rectangle(degree, {min, max});
        base_area += (max.first - degree.first) * (max.second - degree.second);
    }
    double normalised_area = base_area/range_area;
    return normalised_area;
}

void Uni_B1::compute_area_polynomial(const pair<r2degree>& bounds) {

    int num_rows = d1.get_num_rows();
    r2degree range = bounds.second-bounds.first;
    double range_area = range.first * range.second;

    area_polynomial.fill(0.0);
    area_polynomial[0] = this->area(bounds);
    area_polynomial[1] += num_rows * this->d1.row_degrees[0].second;
    area_polynomial[2] += num_rows * this->d1.row_degrees[0].first;
    for(const auto& degree :  d1.col_degrees){
        if(degree.first == d1.row_degrees[0].first){
            area_polynomial[1] -= degree.second;
        }
        if(degree.second == d1.row_degrees[0].second){
            area_polynomial[2] -= degree.first;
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
    double range_area = range.first * range.second;

    const r2degree& gen_degree = this->d1.row_degrees[0];
    area_polynomial.fill(0.0);

    r2degree gen_vector = bounds.second - gen_degree;
    area_polynomial[0] += num_rows * gen_vector.first * gen_vector.second;
    area_polynomial[1] -= num_rows * gen_vector.second;
    area_polynomial[2] -= num_rows * gen_vector.first;

    for(const auto& degree : d1.col_degrees){
        require_degree_in_rectangle(degree, bounds);
        r2degree rel_vector = bounds.second - degree;
        area_polynomial[0] -= rel_vector.first* rel_vector.second;
    }

    for(const auto& degree :  d1.col_degrees){
        if(degree.first == gen_degree.first){
            require_degree_in_rectangle(degree, bounds);
            area_polynomial[1] += (bounds.second.second - degree.second);
            if( area_polynomial[1] > 0){
                throw std::domain_error("invalid positive x coefficient in area polynomial");
            }
        }
        if(degree.second == gen_degree.second){
            require_degree_in_rectangle(degree, bounds);
            area_polynomial[2] += (bounds.second.first - degree.first);
            if( test && area_polynomial[2] > 0){
                throw std::domain_error("invalid positive y coefficient in area polynomial");
            }
        }
    }

    for(const auto& degree : d2.col_degrees){
        require_degree_in_rectangle(degree, bounds);
        r2degree rel_vector = bounds.second - degree;
        area_polynomial[0] += rel_vector.first* rel_vector.second;
    }
    for(int i = 0; i < 3; i++){
        area_polynomial[i] /= range_area;
    }
}

double Uni_B1::evaluate_area_polynomial(r2degree d, const pair<r2degree>& bounds) {
    double range_area = (bounds.second.first - bounds.first.first) * (bounds.second.second - bounds.first.second);
    double& x = d.first;
    double& y = d.second;
    return area_polynomial[0] + area_polynomial[1]*x + area_polynomial[2]*y + x*y/range_area;
}

double Uni_B1::evaluate_slope_polynomial(r2degree d, const pair<r2degree>& bounds) {
    double range_area = (bounds.second.first - bounds.first.first) * (bounds.second.second - bounds.first.second);
    double& x = d.first;
    double& y = d.second;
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
