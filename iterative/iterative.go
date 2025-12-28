package main

import (
	"fmt"
	"math"
)

// PrintMatrix prints a matrix
func PrintMatrix(name string, mat [][]float64) {
	fmt.Println(name)
	for i := range mat {
		fmt.Println(mat[i])
	}
}

// Multiply matrices A*B
func Mul(A, B [][]float64) [][]float64 {
	n := len(A)
	m := len(B[0])
	p := len(B)
	C := make([][]float64, n)
	for i := range C {
		C[i] = make([]float64, m)
		for j := 0; j < m; j++ {
			for k := 0; k < p; k++ {
				C[i][j] += A[i][k] * B[k][j]
			}
		}
	}
	return C
}

// Subtract matrices A-B
func Sub(A, B [][]float64) [][]float64 {
	n := len(A)
	m := len(A[0])
	C := make([][]float64, n)
	for i := range C {
		C[i] = make([]float64, m)
		for j := 0; j < m; j++ {
			C[i][j] = A[i][j] - B[i][j]
		}
	}
	return C
}

// Identity matrix
func Identity(n int) [][]float64 {
	I := make([][]float64, n)
	for i := range I {
		I[i] = make([]float64, n)
		I[i][i] = 1
	}
	return I
}

// NormInf computes infinity norm
func NormInf(A [][]float64) float64 {
	max := 0.0
	for i := range A {
		for j := range A[0] {
			if math.Abs(A[i][j]) > max {
				max = math.Abs(A[i][j])
			}
		}
	}
	return max
}

func main() {
	A := [][]float64{
		{4, 2},
		{1, 3},
	}

	// Good initial approximation (can use diagonal inverse)
	B := [][]float64{
		{1.0 / 4, 0},
		{0, 1.0 / 3},
	}

	fmt.Println("Initial approximation B:")
	PrintMatrix("B =", B)

	eps := 1e-6
	maxIter := 100
	var E [][]float64

	for iter := 0; iter < maxIter; iter++ {
		AB := Mul(A, B)
		E = Sub(AB, Identity(len(A)))

		if NormInf(E) < eps {
			break
		}

		// B_new = B * (I - E + E*E)
		term := Identity(len(A))
		for i := 0; i < len(A); i++ {
			for j := 0; j < len(A); j++ {
				term[i][j] -= E[i][j]
			}
		}
		E2 := Mul(E, E)
		for i := 0; i < len(A); i++ {
			for j := 0; j < len(A); j++ {
				term[i][j] += E2[i][j]
			}
		}
		B = Mul(B, term)
	}

	fmt.Println("\nRefined inverse after iterations:")
	PrintMatrix("A^-1 ≈", B)
}
