#ifndef QRDECOMPOSITION_H
#define QRDECOMPOSITION_H



#include <vector>
#include <string>
#include <fstream>

class QRDecomposition
{
private:
    std::vector<std::vector<double> > A;
    std::vector<std::vector<double> > Q;
    std::vector<std::vector<double> > R;
    int n;
    std::ofstream logFile;
    double vectorNorm(const std::vector<double>& vec);
    double dotProduct(const std::vector<double>& a, const std::vector<double>& b);
    std::vector<double> matrixVectorMultiply(const std::vector<std::vector<double> >& matrix, const std::vector<double>& vec);
    std::vector<std::vector<double> > matrixMultiply(const std::vector<std::vector<double> >& A, const std::vector<std::vector<double> >& B);
    std::vector<std::vector<double> > transpose(const std::vector<std::vector<double> >& matrix);
    void logMatrix(const std::string& name, const std::vector<std::vector<double> >& matrix);
    void logVector(const std::string& name, const std::vector<double>& vec);

public:
    QRDecomposition(const std::string& inputFile);
    ~QRDecomposition();
    void readMatrixFromFile(const std::string& filename);
    void initializeMatrices();
    void decompose();
    void verifyDecomposition();
    void printResults();
};;



#endif //QRDECOMPOSITION_H
