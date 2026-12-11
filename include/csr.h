#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>


/** 
 * @brief compressed sprase row matrix representation
 */
struct CSRMatrix {
    uint32_t n;
    std::vector<uint32_t> row_ptr;
    std::vector<uint32_t> col_idx;
    std::vector<double> values;
    std::size_t num_non_zeroes() const {
        return values.size();}
};

/** 
 * @brief loads an .mtx matrix file as a CSRMatrix
 * @param[in] path      path to input file location
 * @return matrix
 */
CSRMatrix load_matrix(const std::string& path);

/**
 * @brief saves a CSRMatrix object as a .csrbin file
 * @param[in] A         CSRMatrix object
 * @param[in] path      path to save location
 */
void save_csr_matrix(const CSRMatrix& A, const std::string& path);

/** 
 * @brief loads a .csrbin matrix as a CSRMatrix object
 * @param[in] path      path to input file location
 * @return matrix
 */
CSRMatrix load_csr_matrix(const std::string& path);

/** 
 * @brief validates CSRMatrix
 * @param[in] A         matrix
 * @return boolean indicator
 */
bool is_valid_mat(const CSRMatrix& A);

/** 
 * @brief multiplies a matrix in CSRMatrix form and a vector
 * @param[in] A         an N x N matrix
 * @param[in] x         a N x 1 vector
 * @return N x 1 vector of result Ax
 */
std::vector<double> matvec(
    const CSRMatrix& A, 
    const std::vector<double>& x
);


/** 
 * @brief returns the number of non-zeroes in a row
 * @param[in] L         lower-triangular matrix
 * @param[in] row       row index
 * @return number of non-zeroes in a row
 */
inline uint32_t row_work(
        const CSRMatrix& L,
        uint32_t row) {
    return L.row_ptr[row + 1] - L.row_ptr[row];
}


/** 
 * @brief solves a single row using forward substitution
 * @param[in] L         lower-triangular matrix
 * @param[in] row       row index
 * @param[in] b         dense vector
 * @param[in] x         output vector
 * @return solution value for the row
 */
inline double solve_row(
        const CSRMatrix& L,
        uint32_t row,
        const double* b,
        const double* x) {
    uint32_t start = L.row_ptr[row];
    uint32_t end = L.row_ptr[row + 1];

    double t = b[row];

    for (uint32_t k = start; k + 1 < end; k++) {
        t -= L.values[k] * x[L.col_idx[k]];
    }

    return t / L.values[end - 1];
}

