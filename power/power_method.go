package main

import (
	"fmt"
	"math"
)

// matVecMul multiplies matrix A by vector x: y = A * x
func matVecMul(A [][]float64, x []float64) []float64 {
	n := len(A)
	y := make([]float64, n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			y[i] += A[i][j] * x[j]
		}
	}
	return y
}

// normInf computes the infinity norm of a vector
func normInf(x []float64) float64 {
	max := 0.0
	for _, v := range x {
		if math.Abs(v) > max {
			max = math.Abs(v)
		}
	}
	return max
}

// normalize normalizes a vector using infinity norm
func normalize(x []float64) []float64 {
	norm := normInf(x)
	y := make([]float64, len(x))
	for i := range x {
		y[i] = x[i] / norm
	}
	return y
}

// dot computes dot product of two vectors
func dot(a, b []float64) float64 {
	sum := 0.0
	for i := range a {
		sum += a[i] * b[i]
	}
	return sum
}

// rayleighQuotient computes λ = (xᵀ A x) / (xᵀ x)
func rayleighQuotient(A [][]float64, x []float64) float64 {
	Ax := matVecMul(A, x)
	return dot(x, Ax) / dot(x, x)
}

// powerMethod computes the dominant eigenvalue and eigenvector
func powerMethod(A [][]float64, x0 []float64, eps float64, maxIter int) (float64, []float64) {
	xPrev := normalize(x0)
	var lambdaPrev float64

	for k := 1; k <= maxIter; k++ {
		y := matVecMul(A, xPrev)
		x := normalize(y)
		lambda := rayleighQuotient(A, x)

		// Convergence check (vector difference)
		diff := 0.0
		for i := range x {
			diff = math.Max(diff, math.Abs(x[i]-xPrev[i]))
		}

		if diff < eps {
			return lambda, x
		}

		xPrev = x
		lambdaPrev = lambda
	}

	return lambdaPrev, xPrev
}

// main demonstrates the power method
func main() {
	A := [][]float64{
		{4, 1},
		{2, 3},
	}

	x0 := []float64{1, 1}
	eps := 0.01
	maxIter := 100

	lambda, x := powerMethod(A, x0, eps, maxIter)

	fmt.Println("Dominant eigenvalue:")
	fmt.Println(lambda)

	fmt.Println("Corresponding eigenvector:")
	fmt.Println(x)

	// Verification: A * x ≈ λ * x
	Ax := matVecMul(A, x)
	fmt.Println("A * x:")
	fmt.Println(Ax)

	fmt.Println("λ * x:")
	fmt.Println([]float64{lambda * x[0], lambda * x[1]})
}
