#include "QRDecomposition.h"
#include <iostream>
#include <cmath>
#include <iomanip>
#include <stdexcept>

// calculate length of vector
double QRDecomposition::vectorNorm(const std::vector<double>& vec)
{
    double sum = 0.0;
    for (size_t i = 0; i < vec.size(); ++i)
    {
        sum += vec[i] * vec[i];
    }
    return std::sqrt(sum);
}

// calculate dot product
double QRDecomposition::dotProduct(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size())
    {
        throw std::runtime_error("Vector dimensions do not match for dot product");
    }
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        sum += a[i] * b[i];
    }
    return sum;
}

// multiply matrix by vector
std::vector<double> QRDecomposition::matrixVectorMultiply(const std::vector<std::vector<double> >& matrix,
                                                         const std::vector<double>& vec)
{
    if (matrix.empty() || matrix[0].size() != vec.size())
    {
        throw std::runtime_error("Matrix-vector multiplication dimension mismatch");
    }

    std::vector<double> result(matrix.size(), 0.0);
    for (size_t i = 0; i < matrix.size(); ++i)
    {
        for (size_t j = 0; j < vec.size(); ++j)
        {
            result[i] += matrix[i][j] * vec[j];
        }
    }
    return result;
}

// multiply two matrices
std::vector<std::vector<double> > QRDecomposition::matrixMultiply(const std::vector<std::vector<double> >& A,
                                                                 const std::vector<std::vector<double> >& B)
{
    if (A.empty() || B.empty() || A[0].size() != B.size())
    {
        throw std::runtime_error("Matrix multiplication dimension mismatch");
    }

    std::vector<std::vector<double> > result(A.size(), std::vector<double>(B[0].size(), 0.0));
    for (size_t i = 0; i < A.size(); ++i)
    {
        for (size_t j = 0; j < B[0].size(); ++j)
        {
            for (size_t k = 0; k < B.size(); ++k)
            {
                result[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return result;
}

// transpose matrix
std::vector<std::vector<double> > QRDecomposition::transpose(const std::vector<std::vector<double> >& matrix)
{
    if (matrix.empty())
    {
        throw std::runtime_error("Cannot transpose empty matrix");
    }

    std::vector<std::vector<double> > result(matrix[0].size(), std::vector<double>(matrix.size()));
    for (size_t i = 0; i < matrix.size(); ++i)
    {
        for (size_t j = 0; j < matrix[0].size(); ++j)
        {
            result[j][i] = matrix[i][j];
        }
    }
    return result;
}

// print matrix to log file
void QRDecomposition::logMatrix(const std::string& name, const std::vector<std::vector<double> >& matrix)
{
    logFile << name << ":" << std::endl;
    for (size_t i = 0; i < matrix.size(); ++i)
    {
        const std::vector<double>& row = matrix[i];
        for (size_t j = 0; j < row.size(); ++j)
        {
            logFile << std::setw(12) << std::fixed << std::setprecision(6) << row[j];
        }
        logFile << std::endl;
    }
    logFile << std::endl;
}

// print vector to log file
void QRDecomposition::logVector(const std::string& name, const std::vector<double>& vec)
{
    logFile << name << ": [";
    for (size_t i = 0; i < vec.size(); ++i)
    {
        logFile << std::fixed << std::setprecision(6) << vec[i];
        if (i < vec.size() - 1) logFile << ", ";
    }
    logFile << "]" << std::endl << std::endl;
}

// constructor
QRDecomposition::QRDecomposition(const std::string& inputFile)
{
    logFile.open("qr_decomposition.log");
    if (!logFile.is_open())
    {
        throw std::runtime_error("Cannot open log file for writing");
    }

    logFile << "=== QR Decomposition using Householder Transformations ===" << std::endl;
    logFile << "Input file: " << inputFile << std::endl << std::endl;

    readMatrixFromFile(inputFile);

    logFile << "Original matrix A (" << n << "x" << n << "):" << std::endl;
    logMatrix("A", A);

    initializeMatrices();

    logFile << "Initialization complete." << std::endl;
    logFile << "Q0 = I (identity matrix)" << std::endl;
    logFile << "R0 = A" << std::endl << std::endl;
}

// read matrix from file
void QRDecomposition::readMatrixFromFile(const std::string& filename)
{
    std::ifstream file(filename);
    if (!file.is_open())
    {
        throw std::runtime_error("Cannot open input file: " + filename);
    }

    logFile << "Reading matrix from file: " << filename << std::endl;

    // read matrix size
    file >> n;
    if (n <= 0)
    {
        throw std::runtime_error("Invalid matrix dimension: " + std::to_string(n));
    }

    logFile << "Matrix dimension: " << n << "x" << n << std::endl;

    // read matrix elements
    A = std::vector<std::vector<double> >(n, std::vector<double>(n));
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            if (!(file >> A[i][j]))
            {
                throw std::runtime_error("Error reading matrix element at position (" +
                                       std::to_string(i) + "," + std::to_string(j) + ")");
            }
        }
    }

    file.close();
    logFile << "Matrix successfully loaded." << std::endl << std::endl;
}

// initialize Q and R matrices
void QRDecomposition::initializeMatrices()
{
    // Q starts as identity matrix
    Q = std::vector<std::vector<double> >(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i)
    {
        Q[i][i] = 1.0;
    }

    // R starts as copy of A
    R = A;
}

// do QR decomposition
void QRDecomposition::decompose()
{
    logFile << "=== Starting QR Decomposition ===" << std::endl << std::endl;

    for (int i = 0; i < n - 1; ++i)
    {
        logFile << "=== Iteration " << (i + 1) << " ===" << std::endl;

        // step 1: get column vector
        std::vector<double> ared;
        for (int j = i; j < n; ++j)
        {
            ared.push_back(R[j][i]);
        }

        logFile << "Step 1: Reduced column vector a_red" << std::endl;
        logVector("a_red", ared);

        // step 2: calculate gamma
        double gamma;
        if (ared[0] >= 0)
        {
            gamma = vectorNorm(ared);
        }
        else
        {
            gamma = -vectorNorm(ared);
        }

        logFile << "Step 2: Coefficient gamma = " << std::fixed << std::setprecision(6) << gamma << std::endl << std::endl;

        // step 3: calculate vector h
        std::vector<double> h = ared;
        h[0] += gamma;

        logFile << "Step 3: Vector h = a_red + gamma * e1" << std::endl;
        logVector("h", h);

        // step 4: calculate beta
        double beta = vectorNorm(h);

        logFile << "Step 4: Coefficient beta = ||h|| = " << std::fixed << std::setprecision(6) << beta << std::endl << std::endl;

        // step 5: calculate unit vector e
        std::vector<double> e = h;
        for (size_t j = 0; j < e.size(); ++j)
        {
            e[j] /= beta;
        }

        logFile << "Step 5: Unit vector e = h / beta" << std::endl;
        logVector("e", e);

        // create Householder submatrix
        int subDim = n - i;
        std::vector<std::vector<double> > Hsub(subDim, std::vector<double>(subDim, 0.0));

        // start with identity matrix
        for (int j = 0; j < subDim; ++j)
        {
            Hsub[j][j] = 1.0;
        }

        // subtract 2*e*e^T
        for (int j = 0; j < subDim; ++j)
        {
            for (int k = 0; k < subDim; ++k)
            {
                Hsub[j][k] -= 2.0 * e[j] * e[k];
            }
        }

        logFile << "Step 5: Householder submatrix H_sub = I - 2*e*e^T" << std::endl;
        logMatrix("H_sub", Hsub);

        // step 6: build full Householder matrix
        std::vector<std::vector<double> > H(n, std::vector<double>(n, 0.0));

        // set identity part
        for (int j = 0; j < i; ++j)
        {
            H[j][j] = 1.0;
        }

        // set Householder part
        for (int j = 0; j < subDim; ++j)
        {
            for (int k = 0; k < subDim; ++k)
            {
                H[i + j][i + k] = Hsub[j][k];
            }
        }

        logFile << "Step 6: Full Householder matrix H" << std::endl;
        logMatrix("H", H);

        // step 7: update R
        R = matrixMultiply(H, R);

        logFile << "Step 7: Updated R matrix" << std::endl;
        logMatrix("R", R);

        // step 8: update Q
        std::vector<std::vector<double> > HT = transpose(H);
        Q = matrixMultiply(Q, HT);

        logFile << "Step 8: Updated Q matrix" << std::endl;
        logMatrix("Q", Q);

        logFile << "=== End of Iteration " << (i + 1) << " ===" << std::endl << std::endl;
    }

    logFile << "=== QR Decomposition Complete ===" << std::endl << std::endl;
}

// check if A = Q * R
void QRDecomposition::verifyDecomposition()
{
    logFile << "=== Verification: A = Q * R ===" << std::endl;

    std::vector<std::vector<double> > QR = matrixMultiply(Q, R);

    logFile << "Q * R:" << std::endl;
    logMatrix("Q*R", QR);

    logFile << "Original A:" << std::endl;
    logMatrix("A", A);

    // check error
    double maxError = 0.0;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            maxError = std::max(maxError, std::abs(QR[i][j] - A[i][j]));
        }
    }

    logFile << "Maximum error: " << std::scientific << std::setprecision(6) << maxError << std::endl;

    if (maxError < 1e-10)
    {
        logFile << "Verification successful: A = Q * R (within numerical precision)" << std::endl;
    }
    else
    {
        logFile << "Warning: Verification failed - significant error detected" << std::endl;
    }

    logFile << std::endl;
}

// print results
void QRDecomposition::printResults()
{
    std::cout << "\n=== QR Decomposition Results ===" << std::endl;
    std::cout << "Matrix dimension: " << n << "x" << n << std::endl << std::endl;

    std::cout << "Q matrix (orthogonal):" << std::endl;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            std::cout << std::setw(12) << std::fixed << std::setprecision(6) << Q[i][j];
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;

    std::cout << "R matrix (upper triangular):" << std::endl;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            std::cout << std::setw(12) << std::fixed << std::setprecision(6) << R[i][j];
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;

    std::cout << "Detailed log has been written to 'qr_decomposition.log'" << std::endl;
}

// destructor
QRDecomposition::~QRDecomposition()
{
    if (logFile.is_open())
    {
        logFile.close();
    }
}