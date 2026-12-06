// matrizen.cc
#include <iostream>  // notwendig zur Ausgabe

#include "hdnum.hh"  // hdnum header

double intpower(double q, int k) {
    if (k < 0) q = 1.0 / q;
    double product = 1.0;
    for (int i = 0; i < k; i++) product *= q;
    return product;
}

int main() {
    // Teste Korrektheit der Matrixmultiplikation: kleine Fälle
    if (false)
    {
    std::vector<double> base = {1.0, -1.0, 1.000023};
    std::vector<int> dims = {1, 2, 23, 48, 95, 96, 97};
    double highesterror = 0.0;
    for (auto q : base)
        for (auto m : dims)
            for (auto n : dims)
                for (auto k : dims) {
                    std::cout << "Teste " << " q=" << q << " m=" << m
                              << " n=" << n << " k=" << k;
                    hdnum::DenseMatrix<double> A(m, k);
                    hdnum::DenseMatrix<double> B(k, n);
                    hdnum::DenseMatrix<double> C(m, n);
                    for (int i = 0; i < A.rowsize(); ++i)
                        for (int j = 0; j < A.colsize(); ++j)
                            A[i][j] = intpower(q, i + j);
                    for (int i = 0; i < B.rowsize(); ++i)
                        for (int j = 0; j < B.colsize(); ++j)
                            B[i][j] = intpower(q, i + j);
                    for (int i = 0; i < C.rowsize(); ++i)
                        for (int j = 0; j < C.colsize(); ++j) C[i][j] = 0.0;
                    C.umm(A, B);
                    double sum = 0.0;
                    for (int alpha = 0; alpha < k; alpha++)
                        sum += intpower(q * q, alpha);
                    double maxerror = 0.0;
                    for (int i = 0; i < C.rowsize(); ++i)
                        for (int j = 0; j < C.colsize(); ++j) {
                            double exactvalue = sum * intpower(q, i + j);
                            double error = exactvalue - C[i][j];
                            maxerror = std::max(maxerror, std::abs(error));
                        }
                    std::cout << " error=" << maxerror << std::endl;
                    if (maxerror > 1e-5) std::cout << C << std::endl;
                    highesterror = std::max(highesterror, maxerror);
                }
    std::cout << "highest error was " << highesterror << std::endl;
              }

    // Teste Korrektheit der Matrixmultiplikation: größere Fälle
    if (false) {
        std::vector<double> base = {1.0, -1.0};
        std::vector<int> dims = {95, 96, 97, 190, 192, 195, 960};
        double highesterror = 0.0;
        for (auto q : base)
            for (auto m : dims)
                for (auto n : dims)
                    for (auto k : dims) {
                        std::cout << "Teste " << " q=" << q << " m=" << m
                                  << " n=" << n << " k=" << k;
                        hdnum::DenseMatrix<double> A(m, k);
                        hdnum::DenseMatrix<double> B(k, n);
                        hdnum::DenseMatrix<double> C(m, n);
                        for (int i = 0; i < A.rowsize(); ++i)
                            for (int j = 0; j < A.colsize(); ++j)
                                A[i][j] = intpower(q, i + j);
                        for (int i = 0; i < B.rowsize(); ++i)
                            for (int j = 0; j < B.colsize(); ++j)
                                B[i][j] = intpower(q, i + j);
                        for (int i = 0; i < C.rowsize(); ++i)
                            for (int j = 0; j < C.colsize(); ++j) C[i][j] = 0.0;
                        C.umm(A, B);
                        double sum = 0.0;
                        for (int alpha = 0; alpha < k; alpha++)
                            sum += intpower(q * q, alpha);
                        double maxerror = 0.0;
                        for (int i = 0; i < C.rowsize(); ++i)
                            for (int j = 0; j < C.colsize(); ++j) {
                                double exactvalue = sum * intpower(q, i + j);
                                double error = exactvalue - C[i][j];
                                maxerror = std::max(maxerror, std::abs(error));
                            }
                        std::cout << " error=" << maxerror << std::endl;
                        if (maxerror > 1e-5) std::cout << C << std::endl;
                        highesterror = std::max(highesterror, maxerror);
                    }
        std::cout << "highest error was " << highesterror << std::endl;
    }

    // Teste Laufzeit für Matrixmultiplikation
    for (int n = 96; n < 20000; n *= 2) {
        hdnum::DenseMatrix<double> A(n, n, 1.25);
        hdnum::DenseMatrix<double> B(n, n, 3.14);
        hdnum::DenseMatrix<double> C(n, n, 0.0);
        hdnum::Timer clock;
        C.umm(A, B);
        auto elapsed = clock.elapsed();
        std::cout << "n=" << n << " t=" << elapsed
                  << " s performance=" << 2.0 * n * n * n / 1e9 / elapsed
                  << " GFLOP/s" << std::endl;
    }
}
