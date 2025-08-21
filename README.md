# QR Decomposition using Householder Transformations

## Overview

This project implements QR decomposition of a square matrix using Householder transformations. 
The QR decomposition factorizes a matrix A into A = Q * R, where Q is an orthogonal matrix and R is an upper triangular matrix.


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