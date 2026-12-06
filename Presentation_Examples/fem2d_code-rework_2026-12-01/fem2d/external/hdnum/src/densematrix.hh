// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
/*
 * File:   densematrix.hh
 * Author: ngo
 *
 * Created on April 15, 2011
 */

#ifndef DENSEMATRIX3_HH
#define DENSEMATRIX3_HH

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "exceptions.hh"
// #include "sparsematrix.hh"
#include <algorithm>

#include "vector.hh"
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace hdnum {

// forward-declare the sparse matrix template to make the transforming
// constructor from hdnum::SparseMatrix -> hdnum::DenseMatrix working
template <typename REAL>
class SparseMatrix;

#ifdef HDNUM_USE_SIMD
    template<typename REAL>
    void compute_block(const REAL* Adata, const REAL* Bdata, REAL* Cdata,
                       std::size_t Am_padded_cols, std::size_t Bm_padded_cols,
                       std::size_t Cm_padded_cols, std::size_t num_rows,
                       std::size_t num_cols, std::size_t simd_width,
                       std::size_t ii, std::size_t i_end, std::size_t jj,
                       std::size_t j_end, std::size_t kk, std::size_t k_end) {
        using simd_t = typename simd_select<REAL>::simd_t;
        const std::size_t col_step = num_cols * simd_width;
        const std::size_t s_end = ii + ((i_end - ii) / num_rows) * num_rows;
        const std::size_t t_end = jj + ((j_end - jj) / col_step) * col_step;

        for (std::size_t s = ii; s < s_end; s += num_rows) {
            for (std::size_t t = jj; t < t_end; t += col_step) {
                simd_t CC[num_rows][num_cols];
                simd_t BB[num_cols];

                // load C
                for (std::size_t r = 0; r < num_rows; ++r) {
                    REAL* c_row = Cdata + (s + r) * Cm_padded_cols;
                    for (std::size_t c = 0; c < num_cols; ++c)
                        CC[r][c].copy_from(c_row + t + c * simd_width,
                                           stex::vector_aligned);
                }

                //
                for (std::size_t u = kk; u < k_end; ++u) {
                    const REAL* b_row = Bdata + u * Bm_padded_cols;

                    for (std::size_t c = 0; c < num_cols; ++c)
                        BB[c].copy_from(b_row + t + c * simd_width,
                                        stex::vector_aligned);

                    for (std::size_t r = 0; r < num_rows; ++r) {
                        simd_t AA(Adata[(s + r) * Am_padded_cols + u]);

                        for (std::size_t c = 0; c < num_cols; ++c)
                            CC[r][c] += AA * BB[c];
                    }
                }

                // write back C
                for (std::size_t r = 0; r < num_rows; ++r) {
                    REAL* c_row = Cdata + (s + r) * Cm_padded_cols;
                    for (std::size_t c = 0; c < num_cols; ++c)
                        CC[r][c].copy_to(c_row + t + c * simd_width,
                                         stex::vector_aligned);
                }
            }
        }
        // rechter Mikro-Tail, aber SIMD über Spalten
        for (std::size_t s = ii; s < s_end; s += num_rows) {
            for (std::size_t t = t_end; t < j_end; t += simd_width) {
                simd_t CC[num_rows];

                for (std::size_t r = 0; r < num_rows; ++r) {
                    REAL* c_row = Cdata + (s + r) * Cm_padded_cols;
                    CC[r].copy_from(c_row + t, stex::vector_aligned);
                }

                for (std::size_t u = kk; u < k_end; ++u) {
                    const REAL* b_row = Bdata + u * Bm_padded_cols;
                    simd_t BB;
                    BB.copy_from(b_row + t, stex::vector_aligned);

                    for (std::size_t r = 0; r < num_rows; ++r) {
                        simd_t AA(Adata[(s + r) * Am_padded_cols + u]);
                        CC[r] += AA * BB;
                    }
                }

                for (std::size_t r = 0; r < num_rows; ++r) {
                    REAL* c_row = Cdata + (s + r) * Cm_padded_cols;
                    CC[r].copy_to(c_row + t, stex::vector_aligned);
                }
            }
        }
        // unterer Mikro-Tail, aber SIMD über Spalten
        for (std::size_t s = s_end; s < i_end; ++s) {
            REAL* c_row = Cdata + s * Cm_padded_cols;

            for (std::size_t t = jj; t < j_end; t += simd_width) {
                simd_t CC;
                CC.copy_from(c_row + t, stex::vector_aligned);

                for (std::size_t u = kk; u < k_end; ++u) {
                    const REAL* b_row = Bdata + u * Bm_padded_cols;

                    simd_t BB;
                    BB.copy_from(b_row + t, stex::vector_aligned);

                    simd_t AA(Adata[s * Am_padded_cols + u]);
                    CC += AA * BB;
                }

                CC.copy_to(c_row + t, stex::vector_aligned);
            }
        }
    }
#endif


/*! \brief Class with mathematical matrix operations
 */
template <typename REAL>
class DenseMatrix {
public:
    using value_type = REAL;

    /** \brief Type used for array indices */
    typedef std::size_t size_type;
    typedef typename std::vector<REAL, AlignedAllocator<REAL, 32>> VType;
    typedef typename VType::const_iterator ConstVectorIterator;
    typedef typename VType::iterator VectorIterator;

private:
    VType m_data;               // Matrix data is stored in an STL vector!
    std::size_t m_rows;         // Number of Matrix rows
    std::size_t m_cols;         // Number of Matrix columns
    std::size_t m_padded_cols;  // Number of Padded Matrix columns

    static bool bScientific;
    static std::size_t nIndexWidth;
    static std::size_t nValueWidth;
    static std::size_t nValuePrecision;

    static size_type padding(size_type cols) {
#ifdef HDNUM_USE_SIMD
        if constexpr (simd_select<REAL>::use_simd) {
            constexpr size_type simd_width =
                hdnum_simd_std::native_simd<REAL>::size();

            return hdnum::padded_size(cols, simd_width);
        }
#endif

        return cols;
    }
    //! function to calculate the modulus of a value
    REAL myabs(REAL x) const {
        if (x >= REAL(0))
            return x;
        else
            return -x;
    }

    //! get matrix element for write access:
    inline REAL& at(const std::size_t row, const std::size_t col) {
        return m_data[row * m_padded_cols + col];
    }

    //! get matrix element for read-only access:
    inline const REAL& at(const std::size_t row, const std::size_t col) const {
        return m_data[row * m_padded_cols + col];
    }

public:
    //! default constructor (empty Matrix)
    DenseMatrix() : m_data(), m_rows(0), m_cols(0), m_padded_cols(0) {}

    //! constructor
    DenseMatrix(const std::size_t _rows, const std::size_t _cols,
                const REAL def_val = 0)
        : m_data(_rows * padding(_cols), REAL(0)), m_rows(_rows), m_cols(_cols),
          m_padded_cols(padding(_cols)) {
        for (std::size_t i = 0; i < m_rows; ++i) {
            for (std::size_t j = 0; j < m_cols; ++j) {
                (*this)(i, j) = def_val;
            }
        }
    }

    //! constructor from initializer list
    DenseMatrix(const std::initializer_list<std::initializer_list<REAL>>& v) {
        m_rows = v.size();
        m_cols = v.begin()->size();
        m_padded_cols = padding(m_cols);

        m_data.assign(m_rows * m_padded_cols, REAL(0));

        std::size_t i = 0;
        for (const auto& row : v) {
            if (row.size() != m_cols) {
                std::cout << "Zeilen der Matrix nicht gleich lang" << std::endl;
                exit(1);
            }
            std::size_t j = 0;
            for (const auto& elem : row) {
                (*this)(i, j) = elem;
                ++j;
            }
            ++i;
        }
    }

    //! constructor from hdnum::SparseMatrix
    template <typename REAL2>
    DenseMatrix(const hdnum::SparseMatrix<REAL2>& other)
        : m_data(other.rowsize() * padding(other.colsize()), REAL(0)),
          m_rows(other.rowsize()), m_cols(other.colsize()),
          m_padded_cols(padding(other.colsize())) {
        using counter_type = typename hdnum::SparseMatrix<REAL2>::size_type;
        for (auto& row : other)
            for (auto it = row.begin(); it != row.end(); it++)
                this->operator[](row.index())[it.index()] = it.value();
    }

    void addNewRow(const hdnum::Vector<REAL>& rowvector) {
        const std::size_t new_cols = rowvector.get_logical_size();
        if (m_rows == 0) {
            m_cols = new_cols;
            m_padded_cols = padding(m_cols);
        } else if (new_cols != m_cols) {
            HDNUM_ERROR("addNewRow: Zeilengröße ist Inkompatibel");
        }
        for (std::size_t i = 0; i < m_cols; ++i) {
            m_data.push_back(rowvector[i]);
        }
        for (std::size_t i = m_cols; i < m_padded_cols; ++i) {
            m_data.push_back(REAL(0));
        }
        ++m_rows;
    }

    /*
    // copy constructor (not needed, since it inherits from the STL vector)
    DenseMatrix( const DenseMatrix& A )
    {
    this->m_data = A.m_data;
    m_rows = A.m_rows;
    m_cols = A.m_cols;
    }
    */

    /*!
      \brief get number of rows of the matrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(4,5);
      size_t nRows = A.rowsize();
      std::cout << "Matrix A has " << nRows << " rows." << std::endl;
      \endcode

      \b Output:
      \verbatim
      Matrix A has 4 rows.
      \endverbatim
    */
    size_t rowsize() const { return m_rows; }

    /*!
      \brief get number of columns of the matrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(4,5);
      size_t nColumns = A.colsize();
      std::cout << "Matrix A has " << nColumns << " columns." << std::endl;
      \endcode

      \b Output:
      \verbatim
      Matrix A has 5 columns.
      \endverbatim
    */
    size_t colsize() const { return m_cols; }

    // pretty-print output properties
    bool scientific() const { return bScientific; }

    /*!
      \brief   Switch between floating point (default=true) and fixed point
      (false) display

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(4,4);
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(3); identity(A);  // Defines the identity
      matrix of the same dimension std::cout << "A=" << A << std::endl; \endcode

      \b Output:
      \verbatim
      A=
      0        1        2        3
      0     1.000    0.000    0.000    0.000
      1     0.000    1.000    0.000    0.000
      2     0.000    0.000    1.000    0.000
      3     0.000    0.000    0.000    1.000
      \endverbatim
    */
    void scientific(bool b) const { bScientific = b; }

    //! get index field width for pretty-printing
    std::size_t iwidth() const { return nIndexWidth; }

    //! get data field width for pretty-printing
    std::size_t width() const { return nValueWidth; }

    //! get data precision for pretty-printing
    std::size_t precision() const { return nValuePrecision; }

    //! set index field width for pretty-printing
    void iwidth(std::size_t i) const { nIndexWidth = i; }

    //! set data field width for pretty-printing
    void width(std::size_t i) const { nValueWidth = i; }

    //! set data precision for pretty-printing
    void precision(std::size_t i) const { nValuePrecision = i; }

    /*!
      \brief (i,j)-operator for accessing entries of a (m x n)-matrix directly

      \param[in] row row index (0...m-1)
      \param[in] col column index (0...n-1)

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(4,4);
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(3);

      identity(A);  // Defines the identity matrix of the same dimension
      std::cout << "A=" << A << std::endl;

      std::cout << "reading A(0,0)=" << A(0,0) << std::endl;

      std::cout << "resetting A(0,0) and A(2,3)..." << std::endl;
      A(0,0) = 1.234;
      A(2,3) = 432.1;

      std::cout << "A=" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2        3
      0     1.000    0.000    0.000    0.000
      1     0.000    1.000    0.000    0.000
      2     0.000    0.000    1.000    0.000
      3     0.000    0.000    0.000    1.000

      reading A(0,0)=1.000
      resetting A(0,0) and A(2,3)...
      A=
      0        1        2        3
      0     1.234    0.000    0.000    0.000
      1     0.000    1.000    0.000    0.000
      2     0.000    0.000    1.000  432.100
      3     0.000    0.000    0.000    1.000
      \endverbatim
    */
    // overloaded element access operators
    // write access on matrix element A_ij using A(i,j)
    inline REAL& operator()(const std::size_t row, const std::size_t col) {
        assert(row < m_rows && col < m_cols);
        return at(row, col);
    }

    //! read-access on matrix element A_ij using A(i,j)
    inline const REAL& operator()(const std::size_t row,
                                  const std::size_t col) const {
        assert(row < m_rows && col < m_cols);
        return at(row, col);
    }

    //! read-access on matrix element A_ij using A[i][j]
    const ConstVectorIterator operator[](const std::size_t row) const {
        assert(row < m_rows);
        return m_data.begin() + row * m_padded_cols;
    }

    //! write-access on matrix element A_ij using A[i][j]
    VectorIterator operator[](const std::size_t row) {
        assert(row < m_rows);
        return m_data.begin() + row * m_padded_cols;
    }

    /*!
      \brief assignment operator

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(4,4);
      spd(A);
      hdnum::DenseMatrix<double> B(4,4);
      B = A;
      std::cout << "B=" << B << std::endl;
      \endcode

      \b Output:
      \verbatim
      B=
      0          1          2          3
      0   4.000e+00 -1.000e+00 -2.500e-01 -1.111e-01
      1  -1.000e+00  4.000e+00 -1.000e+00 -2.500e-01
      2  -2.500e-01 -1.000e+00  4.000e+00 -1.000e+00
      3  -1.111e-01 -2.500e-01 -1.000e+00  4.000e+00
      \endverbatim
    */
    DenseMatrix& operator=(const DenseMatrix& A) {
        m_data = A.m_data;
        m_rows = A.m_rows;
        m_cols = A.m_cols;
        m_padded_cols = A.m_padded_cols;
        return *this;
    }

    /*!
      \brief assignment from a scalar value

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(2,3);
      A = 5.432;
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(3); std::cout << "A=" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2
      0     5.432    5.432    5.432
      1     5.432    5.432    5.432
      \endverbatim
    */
    DenseMatrix& operator=(const REAL value) {
        for (std::size_t i = 0; i < rowsize(); i++)
            for (std::size_t j = 0; j < colsize(); j++) (*this)(i, j) = value;
        return *this;
    }

    /*!
      \brief Submatrix extraction

      Returns a new matrix that is a subset of the components
      of the given matrix.

      \param[in] i first row index of the new matrix
      \param[in] j first column index of the new matrix
      \param[in] rows row size of the new matrix, i.e. it has components
      [i,i+rows-1] \param[in] cols column size of the new matrix, i.e. it has
      components [j,j+cols-1]
    */
    DenseMatrix sub(size_type i, size_type j, size_type rows, size_type cols) {
        DenseMatrix A(rows, cols);
        DenseMatrix& self = *this;
        for (size_type k1 = 0; k1 < rows; k1++) {
            for (size_type k2 = 0; k2 < cols; k2++) {
                A[k1][k2] = self[k1 + i][k2 + j];
            }
        }
        return A;
    }

    /*!
      \brief Transposition

      Return the transposed as a new matrix.
    */
    DenseMatrix transpose() const {
        DenseMatrix A(m_cols, m_rows);
        for (size_type i = 0; i < m_rows; i++) {
            for (size_type j = 0; j < m_cols; j++) {
                A[j][i] = this->operator[](i)[j];
            }
        }
        return A;
    }

    // Basic Matrix Operations

    /*!
      \brief Addition assignment

      Implements A += B matrix  addition

      \param[in] B another Matrix
    */
    DenseMatrix& operator+=(const DenseMatrix& B) {
        for (size_type i = 0; i < rowsize(); ++i) {
            for (size_type j = 0; j < colsize(); ++j) {
                (*this)(i, j) += B(i, j);
            }
        }
        return *this;
    }

    /*!
      \brief Subtraction assignment

      Implements A -= B matrix subtraction

      \param[in] B another matrix
    */
    DenseMatrix& operator-=(const DenseMatrix& B) {
        for (std::size_t i = 0; i < rowsize(); ++i)
            for (std::size_t j = 0; j < colsize(); ++j)
                (*this)(i, j) -= B(i, j);
        return *this;
    }

    /*!
      \brief Scalar multiplication assignment

      Implements A *= s where s is a scalar

      \param[in] s scalar value to multiply with

      \b Example:
      \code
      double s = 0.5;
      hdnum::DenseMatrix<double> A(2,3,1.0);
      std::cout << "A=" << A << std::endl;
      A *= s;
      std::cout << "A=" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0          1          2
      0   1.000e+00  1.000e+00  1.000e+00
      1   1.000e+00  1.000e+00  1.000e+00

      0.5*A =
      0          1          2
      0   5.000e-01  5.000e-01  5.000e-01
      1   5.000e-01  5.000e-01  5.000e-01
      \endverbatim
    */
    DenseMatrix& operator*=(const REAL s) {
        for (std::size_t i = 0; i < rowsize(); ++i)
            for (std::size_t j = 0; j < colsize(); ++j) (*this)(i, j) *= s;
        return *this;
    }

    /*!
      \brief Scalar division assignment

      Implements A /= s where s is a scalar

      \param[in] s scalar value to multiply with

      \b Example:
      \code
      double s = 0.5;
      hdnum::DenseMatrix<double> A(2,3,1.0);
      std::cout << "A=" << A << std::endl;
      A /= s;
      std::cout << "A=" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0          1          2
      0   1.000e+00  1.000e+00  1.000e+00
      1   1.000e+00  1.000e+00  1.000e+00

      A/0.5 =
      0          1          2
      0   2.000e+00  2.000e+00  2.000e+00
      1   2.000e+00  2.000e+00  2.000e+00
      \endverbatim

    */
    DenseMatrix& operator/=(const REAL s) {
        for (std::size_t i = 0; i < rowsize(); ++i)
            for (std::size_t j = 0; j < colsize(); ++j) (*this)(i, j) /= s;
        return *this;
    }

    /*!
      \brief Scaled update of a Matrix

      Implements A += s*B where s is a scalar and B a matrix

      \param[in] s scalar value to multiply with
      \param[in] B another matrix

      \b Example:
      \code
      double s = 0.5;
      hdnum::DenseMatrix<double> A(2,3,1.0);
      hdnum::DenseMatrix<double> B(2,3,2.0);
      A.update(s,B);
      std::cout << "A + s*B =" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      A + s*B =
      0          1          2
      0       1.500      1.500      1.500
      1       1.500      1.500      1.500
      \endverbatim

    */
    void update(const REAL s, const DenseMatrix& B) {
        for (std::size_t i = 0; i < rowsize(); ++i)
            for (std::size_t j = 0; j < colsize(); ++j)
                (*this)(i, j) += s * B(i, j);
    }

    /*!
      \brief matrix vector product y = A*x

      Implements y = A*x where x and y are a vectors and A is a matrix

      \param[in] y reference to the resulting Vector
      \param[in] x constant reference to a Vector

      \b Example:
      \code
      hdnum::Vector<double> x(3,10.0);
      hdnum::Vector<double> y(2);
      hdnum::DenseMatrix<double> A(2,3,1.0);

      x.scientific(false); // fixed point representation for all Vector objects
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects

      std::cout << "A =" << A << std::endl;
      std::cout << "x =" << x << std::endl;
      A.mv(y,x);
      std::cout << "y = A*x =" << y << std::endl;
      \endcode

      \b Output:
      \verbatim
      A =
      0          1          2
      0       1.000      1.000      1.000
      1       1.000      1.000      1.000

      x =
      [ 0]     10.0000000
      [ 1]     10.0000000
      [ 2]     10.0000000

      y = A*x =
      [ 0]     30.0000000
      [ 1]     30.0000000
      \endverbatim

    */
    template <class V>
    void mv_hdnum(Vector<V>& y, const Vector<V>& x) const {
        if (this->rowsize() != y.get_logical_size())
            HDNUM_ERROR("mv: size of A and y do not match");
        if (this->colsize() != x.get_logical_size())
            HDNUM_ERROR("mv: size of A and x do not match");
        for (std::size_t i = 0; i < rowsize(); ++i) {
            y[i] = 0;
            for (std::size_t j = 0; j < colsize(); ++j)
                y[i] += (*this)(i, j) * x[j];
        }
    }

    template <class V>
    void mv(Vector<V>& y, const Vector<V>& x) const {
#ifdef HDNUM_USE_SIMD
        if constexpr (simd_select<V>::use_simd) {
            mv_simd(y, x);
        } else {
            mv_hdnum(y, x);
        }
#else
        mv_hdnum(y, x);
#endif
    }

    template <class V>
    void mv_simd(Vector<V>& y, const Vector<V>& x) const {
#ifdef HDNUM_USE_SIMD
        using simd_t = typename simd_select<V>::simd_t;

        static_assert(simd_select<V>::use_simd,
                      "mv_simd nur mit float/double möglich");

        constexpr std::size_t simd_width = simd_t::size();
        constexpr std::size_t alignment = stex::memory_alignment_v<simd_t, V>;

        static_assert((simd_width * sizeof(V)) % alignment == 0,
                      "SIMD größe muss ein vielfaches des Alignments sein");

        if (this->rowsize() != y.get_logical_size()) {
            HDNUM_ERROR("mv_simd: rowsize von A und y stimmt nicht überein");
        }

        if (this->colsize() != x.get_logical_size()) {
            HDNUM_ERROR("mv_simd: colsize von A und x stimmt nicht überein");
        }

        const V* x_data = &x[0];

        for (std::size_t i = 0; i < rowsize(); ++i) {
            simd_t simd_sum(V(0));

            const V* a_row = m_data.data() + i * m_padded_cols;

            for (std::size_t j = 0; j < m_padded_cols; j += simd_width) {
                simd_t a_vec;
                simd_t x_vec;

                a_vec.copy_from(a_row + j, stex::vector_aligned);
                x_vec.copy_from(x_data + j, stex::vector_aligned);

                simd_sum += a_vec * x_vec;
            }

            y[i] = stex::reduce(simd_sum);
        }
#else
        mv_hdnum(y, x);
#endif
    }
    /*!
      \brief update matrix vector product y += A*x

      Implements y += A*x where x and y are a vectors and A is a matrix

      \param[in] y reference to the resulting Vector
      \param[in] x constant reference to a Vector

      \b Example:
      \code
      hdnum::Vector<double> x(3,10.0);
      hdnum::Vector<double> y(2,5.0);
      hdnum::DenseMatrix<double> A(2,3,1.0);

      x.scientific(false); // fixed point representation for all Vector objects
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects

      std::cout << "y =" << y << std::endl;
      std::cout << "A =" << A << std::endl;
      std::cout << "x =" << x << std::endl;
      A.umv(y,x);
      std::cout << "y = A*x =" << y << std::endl;
      \endcode

      \b Output:
      \verbatim
      y =
      [ 0]      5.0000000
      [ 1]      5.0000000

      A =
      0          1          2
      0       1.000      1.000      1.000
      1       1.000      1.000      1.000

      x =
      [ 0]     10.0000000
      [ 1]     10.0000000
      [ 2]     10.0000000

      y + A*x =
      [ 0]     35.0000000
      [ 1]     35.0000000
      \endverbatim

    */
    template <class V>
    void umv(Vector<V>& y, const Vector<V>& x) const {
        if (this->rowsize() != y.get_logical_size())
            HDNUM_ERROR("mv: size of A and y do not match");
        if (this->colsize() != x.get_logical_size())
            HDNUM_ERROR("mv: size of A and x do not match");
        for (std::size_t i = 0; i < rowsize(); ++i) {
            for (std::size_t j = 0; j < colsize(); ++j)
                y[i] += (*this)(i, j) * x[j];
        }
    }

    /*!
      \brief update matrix vector product y += sA*x

      Implements y += sA*x where s is a scalar value, x and y are a vectors and
      A is a matrix

      \param[in] y reference to the resulting Vector
      \param[in] s constant reference to a number type
      \param[in] x constant reference to a Vector

      \b Example:
      \code
      double s=0.5;
      hdnum::Vector<double> x(3,10.0);
      hdnum::Vector<double> y(2,5.0);
      hdnum::DenseMatrix<double> A(2,3,1.0);

      x.scientific(false); // fixed point representation for all Vector objects
      A.scientific(false); // fixed point representation for all DenseMatrix
      objects

      std::cout << "y =" << y << std::endl;
      std::cout << "A =" << A << std::endl;
      std::cout << "x =" << x << std::endl;
      A.umv(y,s,x);
      std::cout << "y = s*A*x =" << y << std::endl;
      \endcode

      \b Output:
      \verbatim
      y =
      [ 0]      5.0000000
      [ 1]      5.0000000

      A =
      0          1          2
      0       1.000      1.000      1.000
      1       1.000      1.000      1.000

      x =
      [ 0]     10.0000000
      [ 1]     10.0000000
      [ 2]     10.0000000

      y = s*A*x =
      [ 0]     20.0000000
      [ 1]     20.0000000
      \endverbatim

    */
    template <class V>
    void umv(Vector<V>& y, const V& s, const Vector<V>& x) const {
        if (this->rowsize() != y.get_logical_size())
            HDNUM_ERROR("mv: size of A and y do not match");
        if (this->colsize() != x.get_logical_size())
            HDNUM_ERROR("mv: size of A and x do not match");
        for (std::size_t i = 0; i < rowsize(); ++i) {
            for (std::size_t j = 0; j < colsize(); ++j)
                y[i] += s * (*this)(i, j) * x[j];
        }
    }

    /*!
      \brief assign to matrix product C = A*B to matrix C

      Implements C = A*B where A and B are matrices

      \param[in] A constant reference to a DenseMatrix
      \param[in] B constant reference to a DenseMatrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(2,6,1.0);
      hdnum::DenseMatrix<double> B(6,3,-1.0);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(6);          // use at least 6 columns for displaying
      matrix entries A.precision(3);      // display 3 digits behind the point

      std::cout << "A =" << A << std::endl;
      std::cout << "B =" << B << std::endl;

      hdnum::DenseMatrix<double> C(2,3);
      C.mm(A,B);
      std::cout << "C = A*B =" << C << std::endl;
      \endcode

      \b Output:
      \verbatim
      A =
      0      1      2      3      4      5
      0   1.000  1.000  1.000  1.000  1.000  1.000
      1   1.000  1.000  1.000  1.000  1.000  1.000

      B =
      0      1      2
      0  -1.000 -1.000 -1.000
      1  -1.000 -1.000 -1.000
      2  -1.000 -1.000 -1.000
      3  -1.000 -1.000 -1.000
      4  -1.000 -1.000 -1.000
      5  -1.000 -1.000 -1.000

      C = A*B =
      0      1      2
      0  -6.000 -6.000 -6.000
      1  -6.000 -6.000 -6.000
      \endverbatim

    */
    void mm_hdnum(const DenseMatrix<REAL>& A, const DenseMatrix<REAL>& B) {
        if (this->rowsize() != A.rowsize())
            HDNUM_ERROR("mm: size incompatible");
        if (this->colsize() != B.colsize())
            HDNUM_ERROR("mm: size incompatible");
        if (A.colsize() != B.rowsize()) HDNUM_ERROR("mm: size incompatible");

        for (std::size_t i = 0; i < rowsize(); i++)
            for (std::size_t j = 0; j < colsize(); j++) {
                (*this)(i, j) = 0;
                for (std::size_t k = 0; k < A.colsize(); k++)
                    (*this)(i, j) += A(i, k) * B(k, j);
            }
    }

    void mm(const DenseMatrix<REAL>& A, const DenseMatrix<REAL>& B) {
        if (this->rowsize() != A.rowsize())
            HDNUM_ERROR("mm: size incompatible");
        if (this->colsize() != B.colsize())
            HDNUM_ERROR("mm: size incompatible");
        if (A.colsize() != B.rowsize()) HDNUM_ERROR("mm: size incompatible");

        for (std::size_t i = 0; i < rowsize(); ++i) {
            REAL* c_row = m_data.data() + i * m_padded_cols;

            for (std::size_t j = 0; j < m_padded_cols; ++j) {
                c_row[j] = REAL(0);
            }
        }

        umm(A, B);
    }
    /*!
      \brief add matrix product A*B to matrix C

      Implements C += A*B where A, B and C are matrices

      \param[in] A constant reference to a DenseMatrix
      \param[in] B constant reference to a DenseMatrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(2,6,1.0);
      hdnum::DenseMatrix<double> B(6,3,-1.0);
      hdnum::DenseMatrix<double> C(2,3,0.5);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(6); A.precision(3);

      std::cout << "C =" << C << std::endl;
      std::cout << "A =" << A << std::endl;
      std::cout << "B =" << B << std::endl;

      C.umm(A,B);
      std::cout << "C + A*B =" << C << std::endl;
      \endcode

      \b Output:
      \verbatim
      C =
      0      1      2
      0   0.500  0.500  0.500
      1   0.500  0.500  0.500

      A =
      0      1      2      3      4      5
      0   1.000  1.000  1.000  1.000  1.000  1.000
      1   1.000  1.000  1.000  1.000  1.000  1.000

      B =
      0      1      2
      0  -1.000 -1.000 -1.000
      1  -1.000 -1.000 -1.000
      2  -1.000 -1.000 -1.000
      3  -1.000 -1.000 -1.000
      4  -1.000 -1.000 -1.000
      5  -1.000 -1.000 -1.000

      C + A*B =
      0      1      2
      0  -5.500 -5.500 -5.500
      1  -5.500 -5.500 -5.500
      \endverbatim

    */
    void umm_hdnum(const DenseMatrix<REAL>& A, const DenseMatrix<REAL>& B) {
        if (this->rowsize() != A.rowsize())
            HDNUM_ERROR("mm: size incompatible");
        if (this->colsize() != B.colsize())
            HDNUM_ERROR("mm: size incompatible");
        if (A.colsize() != B.rowsize()) HDNUM_ERROR("mm: size incompatible");

        for (std::size_t i = 0; i < rowsize(); i++)
            for (std::size_t j = 0; j < colsize(); j++)
                for (std::size_t k = 0; k < A.colsize(); k++)
                    (*this)(i, j) += A(i, k) * B(k, j);
    }

#ifndef HDNUM_MM_OMP_MIN_N
#define HDNUM_MM_OMP_MIN_N 192
#endif

    void umm(const DenseMatrix<REAL>& A, const DenseMatrix<REAL>& B) {
#ifdef HDNUM_USE_SIMD
        if constexpr (simd_select<REAL>::use_simd) {
            umm_simd(A, B);
        } else {
            umm_hdnum(A, B);
        }
#else
        umm_hdnum(A, B);
#endif
    }

    void umm_simd(const DenseMatrix<REAL>& A, const DenseMatrix<REAL>& B) {
#ifdef HDNUM_USE_SIMD
        if constexpr (simd_select<REAL>::use_simd) {
            using simd_t = typename simd_select<REAL>::simd_t;

            constexpr std::size_t simd_width = simd_t::size();
            constexpr std::size_t alignment =
                stex::memory_alignment_v<simd_t, REAL>;

            static_assert((simd_width * sizeof(REAL)) % alignment == 0,
                          "SIMD-Blockgroesse in Bytes muss ein Vielfaches des "
                          "Alignments sein");

            if (this->rowsize() != A.rowsize())
                HDNUM_ERROR("umm_simd: C.rowsize() != A.rowsize()");
            if (this->colsize() != B.colsize())
                HDNUM_ERROR("umm_simd: C.colsize() != B.colsize()");
            if (A.colsize() != B.rowsize())
                HDNUM_ERROR("umm_simd: A.colsize() != B.rowsize()");

            constexpr std::size_t num_rows = ((simd_width == 2)   ? 4
                                              : (simd_width == 4) ? 4
                                              : (simd_width == 8) ? 8
                                                                  : 4);
            constexpr std::size_t num_cols = 3;
            constexpr std::size_t M = 96;
            const std::size_t i_main = (A.rowsize() / M) * M;
            const std::size_t j_main = (B.colsize() / M) * M;

#pragma omp parallel for collapse(2) \
    schedule(static) if (rowsize() >= HDNUM_MM_OMP_MIN_N)
            for (std::size_t ii = 0; ii < i_main; ii += M)
                for (std::size_t jj = 0; jj < j_main; jj += M) {
                    // if (omp_get_thread_num()==0)
                    //     std::cout << omp_get_thread_num() << ": " << ii << "
                    //     " << jj << std::endl;
                    const std::size_t i_end = ii + M;
                    const std::size_t j_end = jj + M;

                    for (std::size_t kk = 0; kk < A.colsize(); kk += M) {
                        const std::size_t k_end = std::min(kk + M, A.colsize());
                        compute_block(A.m_data.data(), B.m_data.data(),
                                      m_data.data(), A.m_padded_cols,
                                      B.m_padded_cols, m_padded_cols, num_rows,
                                      num_cols, simd_width, ii, i_end, jj,
                                      j_end, kk, k_end);
                    }
                }
#pragma omp parallel for collapse(2) \
    schedule(static) if (rowsize() >= HDNUM_MM_OMP_MIN_N)
            for (std::size_t ii = 0; ii < i_main; ii += M) {
                for (std::size_t jj = j_main; jj < B.colsize(); jj += M) {
                    const std::size_t i_end = ii + M;
                    const std::size_t j_end = std::min(jj + M, B.colsize());

                    for (std::size_t kk = 0; kk < A.colsize(); kk += M) {
                        const std::size_t k_end = std::min(kk + M, A.colsize());
                        compute_block(A.m_data.data(), B.m_data.data(),
                                      m_data.data(), A.m_padded_cols,
                                      B.m_padded_cols, m_padded_cols, num_rows,
                                      num_cols, simd_width, ii, i_end, jj,
                                      j_end, kk, k_end);
                    }
                }
            }
#pragma omp parallel for collapse(2) \
    schedule(static) if (rowsize() >= HDNUM_MM_OMP_MIN_N)
            for (std::size_t ii = i_main; ii < A.rowsize(); ii += M) {
                for (std::size_t jj = 0; jj < B.colsize(); jj += M) {
                    const std::size_t i_end = std::min(ii + M, A.rowsize());
                    const std::size_t j_end = std::min(jj + M, B.colsize());

                    for (std::size_t kk = 0; kk < A.colsize(); kk += M) {
                        const std::size_t k_end = std::min(kk + M, A.colsize());
                        compute_block(A.m_data.data(), B.m_data.data(),
                                      m_data.data(), A.m_padded_cols,
                                      B.m_padded_cols, m_padded_cols, num_rows,
                                      num_cols, simd_width, ii, i_end, jj,
                                      j_end, kk, k_end);
                    }
                }
            }
        } else {
            umm_hdnum(A, B);
        }
#else
        umm_hdnum(A, B);
#endif
    }

#ifdef HDNUM_USE_SIMD
    void ludecomp_blocked_vectorized_omp_hdnum() {
        constexpr std::size_t M = 48;
        const std::size_t n = rowsize();
        using simd_t = typename hdnum::simd_select<REAL>::simd_t;
        constexpr std::size_t simd_width = simd_t::size();

        if (n != colsize()) {
            HDNUM_ERROR("Matrix ist nicht quadratisch");
        }
        if (n % M != 0) {
            HDNUM_ERROR("Matrixgroesse nicht teilbar durch Blockgroesse");
        }

        constexpr std::size_t num_rows = (simd_width == 2   ? 8
                                          : simd_width == 4 ? 4
                                          : simd_width == 8 ? 8
                                                            : 4);
        constexpr std::size_t num_cols = 3;
        constexpr std::size_t col_step = num_cols * simd_width;

        static_assert(M % num_rows == 0, "M muss durch num_rows teilbar sein");
        static_assert(M % col_step == 0, "M muss durch col_step teilbar sein");

        // simd, aligned, umm_simd matmatmul based I,J,K update Kernel.
        auto update_S_block = [&](std::size_t I, std::size_t J, std::size_t K) {
            for (std::size_t s = I; s < I + M; s += num_rows) {
                for (std::size_t t = J; t < J + M; t += col_step) {
                    simd_t CC[num_rows][num_cols];
                    simd_t BB[num_cols];

                    // C-Block laden: A_IJ
                    for (std::size_t r = 0; r < num_rows; ++r) {
                        REAL* c_row = m_data.data() + (s + r) * m_padded_cols;

                        for (std::size_t c = 0; c < num_cols; ++c) {
                            CC[r][c].copy_from(c_row + t + c * simd_width,
                                               stex::vector_aligned);
                        }
                    }

                    // A_IK * A_KJ berechnen und von A_IJ abziehen
                    for (std::size_t u = K; u < K + M; ++u) {
                        const REAL* b_row = m_data.data() + u * m_padded_cols;

                        for (std::size_t c = 0; c < num_cols; ++c) {
                            BB[c].copy_from(b_row + t + c * simd_width,
                                            stex::vector_aligned);
                        }

                        for (std::size_t r = 0; r < num_rows; ++r) {
                            simd_t AA(m_data[(s + r) * m_padded_cols + u]);

                            for (std::size_t c = 0; c < num_cols; ++c) {
                                CC[r][c] -= AA * BB[c];
                            }
                        }
                    }

                    // aktualisierten A_IJ-Block speichern
                    for (std::size_t r = 0; r < num_rows; ++r) {
                        REAL* c_row = m_data.data() + (s + r) * m_padded_cols;

                        for (std::size_t c = 0; c < num_cols; ++c) {
                            CC[r][c].copy_to(c_row + t + c * simd_width,
                                             stex::vector_aligned);
                        }
                    }
                }
            }
        };

        for (std::size_t K = 0; K < n; K += M) {
            // 1a) LU decomposition of upper left block
            for (std::size_t k = K; k < K + M - 1; ++k)
                for (std::size_t i = k + 1; i < K + M; ++i) {
                    REAL lik = (*this)(i, k) / (*this)(k, k);
                    (*this)(i, k) = lik;
                    for (std::size_t j = k + 1; j < K + M; ++j)
                        (*this)(i, j) -= lik * (*this)(k, j);
                }

// 1b) Remaining blocks in first column
#pragma omp parallel for if ((n - K - M) / M > 4) schedule(static)
            for (std::size_t I = K + M; I < n; I += M)
                for (std::size_t i = I; i < I + M; ++i)
                    for (std::size_t k = K; k < K + M; ++k) {
                        REAL lik = (*this)(i, k) / (*this)(k, k);
                        (*this)(i, k) = lik;
                        for (std::size_t j = k + 1; j < K + M; ++j)
                            (*this)(i, j) -= lik * (*this)(k, j);
                    }

// 2) Solve for U_KJ
#pragma omp parallel for if ((n - K - M) / M > 4) schedule(static)
            for (std::size_t J = K + M; J < n; J += M)
                for (std::size_t i = 0; i < M; ++i)
                    for (std::size_t k = 0; k < i; ++k) {
                        simd_t Lik((*this)(K + i, K + k));
                        for (std::size_t j = 0; j < M; j += simd_width) {
                            simd_t Uij;
                            simd_t Akj;

                            Uij.copy_from(&(*this)[K + i][J + j],
                                          stex::vector_aligned);
                            Akj.copy_from(&(*this)[K + k][J + j],
                                          stex::vector_aligned);
                            Uij -= Lik * Akj;
                            Uij.copy_to(&(*this)[K + i][J + j],
                                        stex::vector_aligned);
                        }
                    }

// 3) Update S
#pragma omp parallel for collapse(2) schedule(static)
            for (std::size_t I = K + M; I < n; I += M) {
                for (std::size_t J = K + M; J < n; J += M) {
                    update_S_block(I, J, K);
                }
            }
        }
    }
// #else
//     {
//         HDNUM_ERROR("USE_SIMD ist Deaktiviert.");
//     }
#endif

    /*!
  \brief set column: make x the k'th column of A

  \param[in] x constant reference to a Vector
  \param[in] k number of the column of A to be set

  \b Example:
  \code
  hdnum::Vector<double> x(2,434.0);
  hdnum::DenseMatrix<double> A(2,6);

  A.scientific(false); // fixed point representation for all DenseMatrix
  objects A.width(8); A.precision(1);

  std::cout << "original A=" << A << std::endl;
  A.sc(x,3);   // redefine fourth column of the matrix
  std::cout << "modified A=" << A << std::endl;
  \endcode

  \b Output:
  \verbatim
  original A=
  0        1        2        3        4        5
  0       0.0      0.0      0.0      0.0      0.0      0.0
  1       0.0      0.0      0.0      0.0      0.0      0.0

  modified A=
  0        1        2        3        4        5
  0       0.0      0.0      0.0    434.0      0.0      0.0
  1       0.0      0.0      0.0    434.0      0.0      0.0
  \endverbatim

*/
    void sc(const Vector<REAL>& x, std::size_t k) {
        if (this->rowsize() != x.get_logical_size())
            HDNUM_ERROR("cc: size incompatible");

        for (std::size_t i = 0; i < rowsize(); i++) (*this)(i, k) = x[i];
    }

    /*!
      \brief set row: make x the k'th row of A

      \param[in] x constant reference to a Vector
      \param[in] k number of the row of A to be set

      \b Example:
      \code
      hdnum::Vector<double> x(3,434.0);
      hdnum::DenseMatrix<double> A(3,3);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(1);

      std::cout << "original A=" << A << std::endl;
      A.sr(x,1);   // redefine second row of the matrix
      std::cout << "modified A=" << A << std::endl;
      \endcode

      \b Output:
      \verbatim
      original A=
      0        1        2
      0       0.0      0.0      0.0
      1       0.0      0.0      0.0
      2       0.0      0.0      0.0

      modified A=
      0        1        2
      0       0.0      0.0      0.0
      1     434.0    434.0    434.0
      2       0.0      0.0      0.0
      \endverbatim

    */
    void sr(const Vector<REAL>& x, std::size_t k) {
        if (this->colsize() != x.get_logical_size())
            HDNUM_ERROR("cc: size incompatible");

        for (std::size_t i = 0; i < colsize(); i++) (*this)(k, i) = x[i];
    }

    //! compute row sum norm
    REAL norm_infty() const {
        REAL norm(0.0);
        for (std::size_t i = 0; i < rowsize(); i++) {
            REAL sum(0.0);
            for (std::size_t j = 0; j < colsize(); j++)
                sum += myabs((*this)(i, j));
            if (sum > norm) norm = sum;
        }
        return norm;
    }

    //! compute column sum norm
    REAL norm_1() const {
        REAL norm(0.0);
        for (std::size_t j = 0; j < colsize(); j++) {
            REAL sum(0.0);
            for (std::size_t i = 0; i < rowsize(); i++)
                sum += myabs((*this)(i, j));
            if (sum > norm) norm = sum;
        }
        return norm;
    }

    /*!
      \brief vector = matrix * vector

      \param[in] x constant reference to a Vector

      \b Example:
      \code
      hdnum::Vector<double> x(3,4.0);
      hdnum::DenseMatrix<double> A(3,3,2.0);
      hdnum::Vector<double> y(3);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(1);

      x.scientific(false); // fixed point representation for all Vector objects
      x.width(8);
      x.precision(1);


      std::cout << "A=" << A << std::endl;
      std::cout << "x=" << x << std::endl;
      y=A*x;
      std::cout << "y=A*x" << y << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2
      0       2.0      2.0      2.0
      1       2.0      2.0      2.0
      2       2.0      2.0      2.0

      x=
      [ 0]     4.0
      [ 1]     4.0
      [ 2]     4.0

      y=A*x
      [ 0]    24.0
      [ 1]    24.0
      [ 2]    24.0
      \endverbatim

    */
    Vector<REAL> operator*(const Vector<REAL>& x) const {
        assert(x.get_logical_size() == colsize());

        Vector<REAL> y(rowsize());
        for (std::size_t r = 0; r < rowsize(); ++r) {
            for (std::size_t c = 0; c < colsize(); ++c) {
                y[r] += at(r, c) * x[c];
            }
        }
        return y;
    }

    /*!
      \brief matrix = matrix * matrix

      \param[in] x constant reference to a DenseMatrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(3,3,2.0);
      hdnum::DenseMatrix<double> B(3,3,4.0);
      hdnum::DenseMatrix<double> C(3,3);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(1);

      std::cout << "A=" << A << std::endl;
      std::cout << "B=" << B << std::endl;
      C=A*B;
      std::cout << "C=A*B=" << C << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2
      0       2.0      2.0      2.0
      1       2.0      2.0      2.0
      2       2.0      2.0      2.0

      B=
      0        1        2
      0       4.0      4.0      4.0
      1       4.0      4.0      4.0
      2       4.0      4.0      4.0

      C=A*B=
      0        1        2
      0      24.0     24.0     24.0
      1      24.0     24.0     24.0
      2      24.0     24.0     24.0
      \endverbatim

    */
    DenseMatrix operator*(const DenseMatrix& x) const {
        assert(colsize() == x.rowsize());

        const std::size_t out_rows = rowsize();
        const std::size_t out_cols = x.colsize();
        DenseMatrix y(out_rows, out_cols, 0.0);
        for (std::size_t r = 0; r < out_rows; ++r)
            for (std::size_t c = 0; c < out_cols; ++c)
                for (std::size_t i = 0; i < colsize(); ++i)
                    y(r, c) += at(r, i) * x(i, c);

        return y;
    }

    /*!
      \brief matrix = matrix + matrix

      \param[in] x constant reference to a DenseMatrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(3,3,2.0);
      hdnum::DenseMatrix<double> B(3,3,4.0);
      hdnum::DenseMatrix<double> C(3,3);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(1);

      std::cout << "A=" << A << std::endl;
      std::cout << "B=" << B << std::endl;
      C=A+B;
      std::cout << "C=A+B=" << C << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2
      0       2.0      2.0      2.0
      1       2.0      2.0      2.0
      2       2.0      2.0      2.0

      B=
      0        1        2
      0       4.0      4.0      4.0
      1       4.0      4.0      4.0
      2       4.0      4.0      4.0

      C=A+B=
      0        1        2
      0       6.0      6.0      6.0
      1       6.0      6.0      6.0
      2       6.0      6.0      6.0
      \endverbatim

    */
    DenseMatrix operator+(const DenseMatrix& x) const {
        assert(colsize() == x.colsize());
        assert(rowsize() == x.rowsize());

        const std::size_t out_rows = rowsize();
        const std::size_t out_cols = x.colsize();
        DenseMatrix y(out_rows, out_cols, 0.0);
        y = *this;
        y += x;
        return y;
    }

    /*!
      \brief matrix = matrix - matrix

      \param[in] x constant reference to a DenseMatrix

      \b Example:
      \code
      hdnum::DenseMatrix<double> A(3,3,2.0);
      hdnum::DenseMatrix<double> B(3,3,4.0);
      hdnum::DenseMatrix<double> C(3,3);

      A.scientific(false); // fixed point representation for all DenseMatrix
      objects A.width(8); A.precision(1);

      std::cout << "A=" << A << std::endl;
      std::cout << "B=" << B << std::endl;
      C=A-B;
      std::cout << "C=A-B=" << C << std::endl;
      \endcode

      \b Output:
      \verbatim
      A=
      0        1        2
      0       2.0      2.0      2.0
      1       2.0      2.0      2.0
      2       2.0      2.0      2.0

      B=
      0        1        2
      0       4.0      4.0      4.0
      1       4.0      4.0      4.0
      2       4.0      4.0      4.0

      C=A-B=
      0        1        2
      0      -2.0     -2.0     -2.0
      1      -2.0     -2.0     -2.0
      2      -2.0     -2.0     -2.0
      \endverbatim

    */
    DenseMatrix operator-(const DenseMatrix& x) const {
        assert(colsize() == x.colsize());
        assert(rowsize() == x.rowsize());

        const std::size_t out_rows = rowsize();
        const std::size_t out_cols = x.colsize();
        DenseMatrix y(out_rows, out_cols, 0.0);
        y = *this;
        y -= x;
        return y;
    }
};

template <typename REAL>
bool DenseMatrix<REAL>::bScientific = true;
template <typename REAL>
std::size_t DenseMatrix<REAL>::nIndexWidth = 10;
template <typename REAL>
std::size_t DenseMatrix<REAL>::nValueWidth = 10;
template <typename REAL>
std::size_t DenseMatrix<REAL>::nValuePrecision = 3;

/*!
  \brief   Output operator for Matrix

  \b Example:
  \code
  hdnum::DenseMatrix<double> A(4,4);
  A.scientific(false); // fixed point representation for all DenseMatrix objects
  A.width(8);
  A.precision(3);
  identity(A);  // Defines the identity matrix of the same dimension
  std::cout << "A=" << A << std::endl;
  \endcode

  \b Output:
  \verbatim
  A=
  0        1        2        3
  0     1.000    0.000    0.000    0.000
  1     0.000    1.000    0.000    0.000
  2     0.000    0.000    1.000    0.000
  3     0.000    0.000    0.000    1.000
  \endverbatim
*/
template <typename REAL>
inline std::ostream& operator<<(std::ostream& s, const DenseMatrix<REAL>& A) {
    s << std::endl;
    s << " " << std::setw(A.iwidth()) << " "
      << "  ";
    for (typename DenseMatrix<REAL>::size_type j = 0; j < A.colsize(); ++j)
        s << std::setw(A.width()) << j << " ";
    s << std::endl;

    for (typename DenseMatrix<REAL>::size_type i = 0; i < A.rowsize(); ++i) {
        s << " " << std::setw(A.iwidth()) << i << "  ";
        for (typename DenseMatrix<REAL>::size_type j = 0; j < A.colsize();
             ++j) {
            if (A.scientific()) {
                s << std::setw(A.width()) << std::scientific << std::showpoint
                  << std::setprecision(A.precision()) << A[i][j] << " ";
            } else {
                s << std::setw(A.width()) << std::fixed << std::showpoint
                  << std::setprecision(A.precision()) << A[i][j] << " ";
            }
        }
        s << std::endl;
    }
    return s;
}

/*!
  make a matrix filled with one scalar value

  \param[in] A reference to a DenseMatrix that shall be filled with entries
  \param[in] t scalar value
*/
template <typename REAL>
inline void fill(DenseMatrix<REAL>& A, const REAL& t) {
    for (typename DenseMatrix<REAL>::size_type i = 0; i < A.rowsize(); ++i)
        for (typename DenseMatrix<REAL>::size_type j = 0; j < A.colsize(); ++j)
            A[i][j] = t;
}

//! make a zero matrix
template <typename REAL>
inline void zero(DenseMatrix<REAL>& A) {
    for (std::size_t i = 0; i < A.rowsize(); ++i)
        for (std::size_t j = 0; j < A.colsize(); ++j) A(i, j) = REAL(0);
}

/*!
  \relates DenseMatrix
  \n
  \b Function: make identity matrix
  \code
  template<class T>
  inline void identity (DenseMatrix<T> &A)
  \endcode
  \param[in] A reference to a DenseMatrix that shall be filled with entries

  \b Example:
  \code
  hdnum::DenseMatrix<double> A(4,4);
  identity(A);

  A.scientific(false); // fixed point representation for all DenseMatrix objects
  A.width(10);
  A.precision(5);

  std::cout << "A=" << A << std::endl;
  \endcode

  \b Output:
  \verbatim
  A=
  0          1          2          3
  0     1.00000    0.00000    0.00000    0.00000
  1     0.00000    1.00000    0.00000    0.00000
  2     0.00000    0.00000    1.00000    0.00000
  3     0.00000    0.00000    0.00000    1.00000
  \endverbatim

*/
template <class T>
inline void identity(DenseMatrix<T>& A) {
    for (typename DenseMatrix<T>::size_type i = 0; i < A.rowsize(); ++i)
        for (typename DenseMatrix<T>::size_type j = 0; j < A.colsize(); ++j)
            if (i == j)
                A[i][i] = T(1);
            else
                A[i][j] = T(0);
}

/*!
  \relates DenseMatrix

  \n
  \b Function: make a symmetric and positive definite matrix
  \code
  template<typename REAL>
  inline void spd (DenseMatrix<REAL> &A)
  \endcode

  \param[in] A reference to a DenseMatrix that shall be filled with entries

  \b Example:
  \code
  hdnum::DenseMatrix<double> A(4,4);
  spd(A);

  A.scientific(false); // fixed point representation for all DenseMatrix objects
  A.width(10);
  A.precision(5);

  std::cout << "A=" << A << std::endl;
  \endcode

  \b Output:
  \verbatim
  A=
  0          1          2          3
  0     4.00000   -1.00000   -0.25000   -0.11111
  1    -1.00000    4.00000   -1.00000   -0.25000
  2    -0.25000   -1.00000    4.00000   -1.00000
  3    -0.11111   -0.25000   -1.00000    4.00000
  \endverbatim

*/
template <typename REAL>
inline void spd(DenseMatrix<REAL>& A) {
    if (A.rowsize() != A.colsize() || A.rowsize() == 0)
        HDNUM_ERROR("need square and nonempty matrix");
    for (std::size_t i = 0; i < A.rowsize(); ++i)
        for (std::size_t j = 0; j < A.colsize(); ++j)
            if (i == j)
                A(i, i) = REAL(4.0);
            else
                A(i, j) = -REAL(1.0) / ((i - j) * (i - j));
}

/*!
  \relates DenseMatrix
  \n
  \b Function:  make a vandermonde matrix
  \code
  template<typename REAL>
  inline void vandermonde (DenseMatrix<REAL> &A, const Vector<REAL> x)
  \endcode

  \param[in] A reference to a DenseMatrix that shall be filled with entries
  \param[in] x constant reference to a Vector

  \b Example:
  \code
  hdnum::Vector<double> x(4);
  fill(x,2.0,1.0);
  hdnum::DenseMatrix<double> A(4,4);
  vandermonde(A,x);

  A.scientific(false); // fixed point representation for all DenseMatrix objects
  A.width(10);
  A.precision(5);

  x.scientific(false); // fixed point representation for all Vector objects
  x.width(10);
  x.precision(5);

  std::cout << "x=" << x << std::endl;
  std::cout << "A=" << A << std::endl;
  \endcode

  \b Output:
  \verbatim
  x=
  [ 0]   2.00000
  [ 1]   3.00000
  [ 2]   4.00000
  [ 3]   5.00000

  A=
  0          1          2          3
  0     1.00000    2.00000    4.00000    8.00000
  1     1.00000    3.00000    9.00000   27.00000
  2     1.00000    4.00000   16.00000   64.00000
  3     1.00000    5.00000   25.00000  125.00000

  \endverbatim

*/
template <typename REAL>
inline void vandermonde(DenseMatrix<REAL>& A, const Vector<REAL> x) {
    if (A.rowsize() != A.colsize() || A.rowsize() == 0)
        HDNUM_ERROR("need square and nonempty matrix");
    if (A.rowsize() != x.get_logical_size())
        HDNUM_ERROR("need A and x of same size");
    for (typename DenseMatrix<REAL>::size_type i = 0; i < A.rowsize(); ++i) {
        REAL p(1.0);
        for (typename DenseMatrix<REAL>::size_type j = 0; j < A.colsize();
             ++j) {
            A[i][j] = p;
            p *= x[i];
        }
    }
}

//! gnuplot output for matrix
template <typename REAL>
inline void gnuplot(const std::string& fname, const DenseMatrix<REAL>& A) {
    std::fstream f(fname.c_str(), std::ios::out);
    for (typename DenseMatrix<REAL>::size_type i = 0; i < A.rowsize(); ++i) {
        for (typename DenseMatrix<REAL>::size_type j = 0; j < A.colsize();
             ++j) {
            if (A.scientific()) {
                f << std::setw(A.width()) << std::scientific << std::showpoint
                  << std::setprecision(A.precision()) << A[i][j];
            } else {
                f << std::setw(A.width()) << std::fixed << std::showpoint
                  << std::setprecision(A.precision()) << A[i][j];
            }
        }
        f << std::endl;
    }
    f.close();
}

/*!
  \relates DenseMatrix
  \brief Read matrix from a text file

  \param[in] filename name of the text file
  \param[in,out] A reference to a DenseMatrix

  \b Example:
  \code
  hdnum::DenseMatrix<number> L;
  readMatrixFromFile("matrixL.dat", L );
  std::cout << "L=" << L << std::endl;
  \endcode

  \b Output:
  \verbatim
  Contents of "matrixL.dat":
  1.000e+00  0.000e+00  0.000e+00
  2.000e+00  1.000e+00  0.000e+00
  3.000e+00  2.000e+00  1.000e+00

  would give:
  L=
  0          1          2
  0   1.000e+00  0.000e+00  0.000e+00
  1   2.000e+00  1.000e+00  0.000e+00
  2   3.000e+00  2.000e+00  1.000e+00
  \endverbatim
*/
template <typename REAL>
inline void readMatrixFromFileDat(const std::string& filename,
                                  DenseMatrix<REAL>& A) {
    std::string buffer;
    std::ifstream fin(filename.c_str());
    std::size_t i = 0;
    std::size_t j = 0;
    if (fin.is_open()) {
        while (std::getline(fin, buffer)) {
            std::istringstream iss(buffer);
            std::vector<REAL> rowvalues;
            while (iss) {
                std::string sub;
                iss >> sub;
                // std::cout << " sub = " << sub.c_str() << ": ";
                if (sub.length() > 0) {
                    REAL a = atof(sub.c_str());
                    // std::cout << std::fixed << std::setw(10) <<
                    // std::setprecision(5) << a;
                    rowvalues.push_back(a);
                }
                j++;
            }
            if (rowvalues.size() > 0) {
                hdnum::Vector<REAL> rowvector(rowvalues.size());
                for (std::size_t k = 0; k < rowvalues.size(); ++k) {
                    rowvector[k] = rowvalues[k];
                }
                A.addNewRow(rowvector);
                i++;
            }
        }
        fin.close();
    } else {
        HDNUM_ERROR("Could not open file!");
    }
}

/*!
  \relates DenseMatrix
  \brief Read matrix from a matrix market file

  \param[in] filename name of the text file
  \param[in,out] A reference to a DenseMatrix

  \b Example:
  \code
  hdnum::DenseMatrix<number> L;
  readMatrixFromFile("matrixL.mtx", L );
  std::cout << "L=" << L << std::endl;
  \endcode

  \b Output:
  \verbatim
  Contents of "matrixL.mtx":
  3 3 6
  1 1 1
  2 1 2
  2 2 1
  3 1 3
  3 2 2
  3 3 1

  would give:
  L=
  0          1          2
  0   1.000e+00  0.000e+00  0.000e+00
  1   2.000e+00  1.000e+00  0.000e+00
  2   3.000e+00  2.000e+00  1.000e+00
  \endverbatim
*/
template <typename REAL>
inline void readMatrixFromFileMatrixMarket(const std::string& filename,
                                           DenseMatrix<REAL>& A) {
    std::string buffer;
    std::ifstream fin(filename.c_str());
    std::size_t i = 0;
    std::size_t j = 0;
    if (fin.is_open()) {
        // ignore all comments from the file (starting with %)
        while (fin.peek() == '%') fin.ignore(2048, '\n');

        std::getline(fin, buffer);
        std::istringstream first_line(buffer);
        first_line >> i >> j;
        DenseMatrix<REAL> A_temp(i, j);

        while (std::getline(fin, buffer)) {
            std::istringstream iss(buffer);

            REAL value {};
            iss >> i >> j >> value;
            // i-1, j-1, because matrix market does not use zero based indexing
            A_temp(i - 1, j - 1) = value;
        }
        A = A_temp;
        fin.close();
    } else {
        HDNUM_ERROR("Could not open file! \"" + filename + "\"");
    }
}

}  // namespace hdnum

#endif  // DENSEMATRIX3_HH
