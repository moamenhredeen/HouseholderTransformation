# QR Decomposition using Householder Transformations

## Overview

This project implements QR decomposition of a square matrix using Householder transformations. The QR decomposition factorizes a matrix A into A = Q * R, where Q is an orthogonal matrix and R is an upper triangular matrix.

## Course Information

- **Course**: Computer Languages for Engineers (CLFE)
- **University**: University of Duisburg-Essen
- **Faculty**: Faculty of Engineering
- **Institute**: Institute of Structural Analysis
- **Semester**: Summer Semester 2025

## Algorithm Description

The implementation follows the Householder transformation method as described in the exam requirements:

1. **Get reduced column vector** `a_red` for the current column
2. **Determine coefficient γ** based on the sign of the first element
3. **Compute vector h** = `a_red` + γ * e₁
4. **Determine coefficient β** = ||h||
5. **Determine unit vector e** and Householder submatrix H_sub = I - 2*e*e^T
6. **Assemble Householder matrix H** with proper block structure
7. **Update R** via R_{i+1} = H * R_i
8. **Update Q** via Q_{i+1} = Q_i * H^T

## Project Structure

```
esmael/
├── main.cpp              # Main function (testing environment/interface)
├── QRDecomposition.h     # Header file for QRDecomposition class
├── QRDecomposition.cpp   # Implementation file for QRDecomposition class
├── matrix.txt            # Sample input file (3x3 matrix)
├── matrix2.txt           # Additional test file (2x2 matrix)
├── qr_decomposition      # Compiled executable
├── qr_decomposition.log  # Detailed log output
└── README.md            # This documentation
```

## Compilation

```bash
clang++ -std=c++11 main.cpp QRDecomposition.cpp -o qr_decomposition
```

## Usage

```bash
./qr_decomposition <input_file>
```

### Input File Format

The input file should contain:
- **Line 1**: Matrix dimension n
- **Lines 2-n+1**: Matrix elements (n × n values)

### Example Input File (matrix.txt)

```
3
1.0 2.0 3.0
4.0 5.0 6.0
7.0 8.0 9.0
```

## Features

### Code Requirements Met

 **Executable out-of-the-box** - Program compiles and runs immediately  
 **Input file support** - Reads matrix from input file  
 **Error handling** - Clear error messages for invalid inputs  
 **Detailed logging** - Comprehensive log file with algorithm progress  
 **Well-structured code** - Meticulous commenting and clear organization  
 **Class-based design** - Main file as interface, algorithm in class methods  

### Algorithm Implementation

 **Householder transformations** - Complete implementation of the 8-step algorithm  
 **Matrix operations** - Vector norms, matrix multiplication, transposition  
 **Step-by-step logging** - Each transformation step is documented  
 **Verification** - Checks that A = Q * R within numerical precision  

### Output

- **Console output**: Final Q and R matrices
- **Log file**: Detailed step-by-step algorithm progress
- **Verification**: Confirms decomposition accuracy

## Example Output

```
=== QR Decomposition Results ===
Matrix dimension: 3x3

Q matrix (orthogonal):
   -0.123091    0.904534    0.408248
   -0.492366    0.301511   -0.816497
   -0.861640   -0.301511    0.408248

R matrix (upper triangular):
   -8.124038   -9.601136  -11.078234
   -0.000000    0.904534    1.809068
   -0.000000   -0.000000    0.000000
```

## Log File

The program generates a detailed log file (`qr_decomposition.log`) containing:
- Original matrix A
- Step-by-step transformation details
- Intermediate matrices Q_i and R_i after each iteration
- Householder matrices and vectors
- Verification results

## Error Handling

The program handles various error conditions:
- Invalid input file format
- Matrix dimension errors
- File I/O errors
- Memory allocation issues

## Technical Details

- **Language**: C++11
- **Compiler**: clang++
- **Data structures**: std::vector for matrices
- **Precision**: Double precision arithmetic
- **Numerical verification**: Checks decomposition accuracy to 1e-10 tolerance

## Academic Integrity

This implementation is created for the Computer Languages for Engineers exam at the University of Duisburg-Essen. The code demonstrates:

- Understanding of numerical algorithms
- C++ programming proficiency
- Software engineering best practices
- Documentation and error handling

## License

This project is created for educational purposes as part of the CLFE course requirements. 