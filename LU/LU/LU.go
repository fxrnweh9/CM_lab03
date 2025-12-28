package LU

import (
	"fmt"
)

// LU performs LU factorization of a square matrix A without pivoting.
// A = L * U
// L is lower triangular with ones on the diagonal
// U is upper triangular
func LU(A [][]float64) (L, U [][]float64, ok bool) {
	n := len(A)

	L = make([][]float64, n)
	U = make([][]float64, n)
	for i := 0; i < n; i++ {
		L[i] = make([]float64, n)
		U[i] = make([]float64, n)
		L[i][i] = 1 // diagonal of L is 1
	}

	for i := 0; i < n; i++ {
		// Compute U row
		for j := i; j < n; j++ {
			sum := 0.0
			for k := 0; k < i; k++ {
				sum += L[i][k] * U[k][j]
			}
			U[i][j] = A[i][j] - sum
		}

		// Zero pivot → matrix is singular
		if U[i][i] == 0 {
			return nil, nil, false
		}

		// Compute L column
		for j := i + 1; j < n; j++ {
			sum := 0.0
			for k := 0; k < i; k++ {
				sum += L[j][k] * U[k][i]
			}
			L[j][i] = (A[j][i] - sum) / U[i][i]
		}
	}

	return L, U, true
}

// InverseLower computes the inverse of a lower triangular matrix L
// using the formula from the theory: L * X = I
func InverseLower(L [][]float64) [][]float64 {
	n := len(L)
	X := make([][]float64, n)

	for i := 0; i < n; i++ {
		X[i] = make([]float64, n)
		X[i][i] = 1
		for j := 0; j < i; j++ {
			sum := 0.0
			for k := j; k < i; k++ {
				sum += L[i][k] * X[k][j]
			}
			X[i][j] = -sum
		}
	}
	return X
}

// InverseUpper computes the inverse of an upper triangular matrix U
// using backward substitution
func InverseUpper(U [][]float64) [][]float64 {
	n := len(U)
	Y := make([][]float64, n)

	for i := 0; i < n; i++ {
		Y[i] = make([]float64, n)
	}

	for i := n - 1; i >= 0; i-- {
		Y[i][i] = 1 / U[i][i]
		for j := i + 1; j < n; j++ {
			sum := 0.0
			for k := i + 1; k <= j; k++ {
				sum += U[i][k] * Y[k][j]
			}
			Y[i][j] = -sum / U[i][i]
		}
	}
	return Y
}

// Mul multiplies two square matrices
func Mul(A, B [][]float64) [][]float64 {
	n := len(A)
	C := make([][]float64, n)

	for i := 0; i < n; i++ {
		C[i] = make([]float64, n)
		for j := 0; j < n; j++ {
			for k := 0; k < n; k++ {
				C[i][j] += A[i][k] * B[k][j]
			}
		}
	}
	return C
}

// PrintMatrix prints a matrix with a title
func PrintMatrix(name string, M [][]float64) {
	fmt.Println(name)
	for _, row := range M {
		fmt.Println(row)
	}
	fmt.Println()
}
