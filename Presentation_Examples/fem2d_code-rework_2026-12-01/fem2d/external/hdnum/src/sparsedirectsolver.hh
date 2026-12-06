#ifndef SPARSEDIRECTSOLVER_HH
#define SPARSEDIRECTSOLVER_HH

namespace hdnum {

// this is the slower version working directly on the map
template <class T>
SparseMatrix<T> sparseLUDecompositionXX(SparseMatrix<T>& A, T drop_tol = 1e-100) 
{
  // declare builder for LU matrix
  typename SparseMatrix<T>::builder LU(A.rowsize(), A.colsize());
  int n = A.rowsize();

  // iterating over all rows of the input matrix
  for (auto row_it = A.begin(); row_it != A.end(); ++row_it) 
  {
    // we are in row #i
    std::size_t i = row_it.index();

    // Initialize the working row i in the builder with row i from A
    for (auto col_it = row_it.begin(); col_it != row_it.end(); col_it++) 
      LU[i][col_it.index()] = col_it.value();

    // eliminate all nonzero entries (i,j) with j<i in working row
    for (auto it_j = LU[i].begin(); it_j->first < i; ++it_j) 
    {
      std::size_t j = it_j->first;              // column index j<i of the element to be eliminated
      auto it_k = LU[j].find(j);                // get iterator to pivot element in pivot row
      if (it_k == LU[j].end())
        throw std::runtime_error("Pivot element not in pattern");
      it_j->second = it_j->second/it_k->second; // elimination factor in the L matrix
      it_k++;                                   // first non-zero element in pivot row above the diagonal
      while (it_k != LU[j].end())               // loop over pivot row
      {
        std::size_t k = it_k->first;
        T update = it_j->second * it_k->second;
        if (std::abs(update)>drop_tol)
          LU[i][k] -= update;
        it_k++;
      }
    }
  }
  return LU.build();
}

// this is the faster version working on a dense row
template <class T>
SparseMatrix<T> sparseLUDecomposition(SparseMatrix<T>& A, T drop_tol = 1e-100) 
{
  // declare builder for LU matrix
  typename SparseMatrix<T>::builder LU(A.rowsize(), A.colsize());
  int n = A.rowsize();

  // use dense working row instead of the map
  std::vector<T> row(n);
  std::vector<int> used(n);

  // iterating over all rows of the input matrix
  for (auto row_it = A.begin(); row_it != A.end(); ++row_it) 
  {
    // we are in row #i
    std::size_t i = row_it.index();

    // Initialize the working row i in the builder with row i from A
    std::fill(row.begin(),row.end(),0.0);
    std::fill(used.begin(),used.end(),0);
    for (auto col_it = row_it.begin(); col_it != row_it.end(); col_it++)
    {
      used[col_it.index()] = 1;
      row[col_it.index()] = col_it.value();
    }

    // eliminate all nonzero entries (i,j) with j<i in working row
    for (std::size_t j = 0; j < i; ++j) 
      if (used[j]>0)
      {
        auto it_k = LU[j].find(j);                // get iterator to pivot element in pivot row
        if (it_k == LU[j].end())
          throw std::runtime_error("Pivot element not in pattern");
        row[j] /= it_k->second; // elimination factor in the L matrix
        it_k++;                                   // first non-zero element in pivot row above the diagonal
        while (it_k != LU[j].end())               // loop over pivot row
        {
          std::size_t k = it_k->first;
          T update = row[j] * it_k->second;
          if (std::abs(update)>drop_tol || used[k]>0)
          {
            row[k] -= update;
            used[k] = 1;
          }
          it_k++;
        }
      }

    // copy working row to map
    for (std::size_t j = 0; j < n; ++j) 
      if (used[j]>0)
        LU[i][j] = row[j];
  }
  return LU.build();
}

template <class T>
hdnum::Vector<T> sparseLUSolver( const SparseMatrix<T>& LU, const hdnum::Vector<T>& b) 
{
  int n = b.size();
  //  std::cout << "Solving system of size: " << n << std::endl;
  //  std::cout << "LU Matrix size: " << LU.rowsize() << "x" << LU.colsize() << std::endl;
  if (n != LU.rowsize())
    throw std::runtime_error("Rhs not same size as matrix");

  // Solve: LU x = b <=> Ly = b and Ux = y 
  // (1) forward elimination Ly = b; store y in x, so we need only one vector
  hdnum::Vector<T> x(n,0.0);
  for (auto row_it = LU.begin(); row_it != LU.end(); ++row_it) 
  {
    std::size_t i = row_it.index();
    x[i] = b[i];
    for (auto col_it = row_it.begin(); col_it.index() < i; ++col_it)
      x[i] -= col_it.value() * x[col_it.index()];
  }

  // (2) backward elimination: Solve Ux = y (x and y are stored in the same vector)
  for (auto row_it = LU.rbegin(); row_it != LU.rend(); ++row_it) 
  {
    std::size_t i = row_it.index();
    // iterate back to front till value before diagonal of LU column
    auto col_it = row_it.rbegin();
    while (col_it.index()>i)
    {
      x[i] -= col_it.value() * x[col_it.index()];
      col_it++;
    }
    x[i] /= col_it.value();
  }

  return x;
}

}

#endif