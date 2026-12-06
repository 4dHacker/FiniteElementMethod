#include <iostream>  // notwendig zur Ausgabe

#include "hdnum.hh"  // hdnum header


/*
 * Sample code how to work with sparse matrices in hdnum
 */
int main() {
    using Number = double;  // choose your number type
    using Matrix = hdnum::SparseMatrix<Number>;
    using Vector = hdnum::Vector<double>;

    // generate a matrix discretizing a diffusion problem
    auto diffusion_coefficient = [](const std::vector<double>& x) {
        return 1.0;
    };
    auto dirichlet_boundary = [](const std::vector<double>& x) { return true; };
    // iterative solvers use shared pointers to the data
    auto pA = std::make_shared<Matrix>(hdnum::diffusion_matrix<double>(50,2,diffusion_coefficient,dirichlet_boundary));
    auto pb = std::make_shared<Vector>(pA->colsize(),1.0);

    // use direct sparse solver
    std::cout << "factorizing sparse matrix ... of size " << pA->rowsize() << std::endl;;
    auto LU = hdnum::sparseLUDecomposition(*pA);
    std::cout << "done" << std::endl;
    std::cout << "solving linear system ... " << std::endl; 
    auto x = hdnum::sparseLUSolver(LU,*pb);
    std::cout << "done" << std::endl;
    Vector d1(*pb);
    pA->umv(d1,(Number)-1.0,x);
    std::cout << "residual norm in direct solver is " << d1.two_norm() << std::endl;


    // use preconditioned CG iterative solver
    // set up ilu preconditioner
    std::cout << "Solving linear system of size " << pA->rowsize() << " iteratively ... " << std::endl;;
    auto pilu = std::make_shared<hdnum::ILUDecomposition<Matrix>>(pA,0);
    auto px = std::make_shared<Vector>(pA->colsize());
    hdnum::PCG<Matrix> cgsolver(pA,pilu,10000,1e-12);
    *px = 0.0;
    cgsolver.apply(*pb,*px);
    std::cout << "done" << std::endl;
    std::cout << "ILU preconditioned CG needed " << cgsolver.getDefects().size() << " iterations" << std::endl;
    Vector d2(*pb);
    pA->umv(d2,(Number)-1.0,*px); 
    std::cout << "residual norm in iterative solver is " << d2.two_norm() << std::endl;

    // compare both solutions
    x -= *px;
    std::cout << "norm of difference of solutions is " << x.two_norm() << std::endl;
}