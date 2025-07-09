#include <iostream>
#include <string>
#include "QRDecomposition.h"


int main(int argc, char* argv[])
{
    try
    {
        // quit, if the input file name is not provided
        if (argc != 2)
        {
            std::cout << "missing input file name\n";
            return 1;
        }

        QRDecomposition qr(argv[1]);
        qr.decompose();
        qr.verifyDecomposition();
        qr.printResults();

        std::cout << "\nProgram completed successfully!\n";

    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}