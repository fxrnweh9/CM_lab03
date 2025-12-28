package main

import (
	"fmt"
	"math"
)

// Helper function to print matrix
func PrintMatrix(name string, mat [][]float64) {
	fmt.Println(name)
	for i := 0; i < len(mat); i++ {
		fmt.Println(mat[i])
	}
}

// Jacobi method for symmetric matrices
func JacobiEigen(A [][]float64, eps float64, maxIter int) (eigenvalues []float64, eigenvectors [][]float64, finalA [][]float64) {
	n := len(A)
	// Copy of A to avoid modifying original
	finalA = make([][]float64, n)
	for i := 0; i < n; i++ {
		finalA[i] = make([]float64, n)
		copy(finalA[i], A[i])
	}

	// Initialize eigenvectors as identity matrix
	V := make([][]float64, n)
	for i := 0; i < n; i++ {
		V[i] = make([]float64, n)
		V[i][i] = 1
	}

	for iter := 0; iter < maxIter; iter++ {
		// Find largest off-diagonal element
		var p, q int
		max := 0.0
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				if math.Abs(finalA[i][j]) > max {
					max = math.Abs(finalA[i][j])
					p = i
					q = j
				}
			}
		}

		if max < eps {
			break // Converged
		}

		// Compute Jacobi rotation
		var c, s float64
		if finalA[p][p] == finalA[q][q] {
			theta := math.Pi / 4
			c = math.Cos(theta)
			s = math.Sin(theta)
		} else {
			tau := (finalA[q][q] - finalA[p][p]) / (2 * finalA[p][q])
			t := math.Copysign(1.0, tau) / (math.Abs(tau) + math.Sqrt(1+tau*tau))
			c = 1 / math.Sqrt(1+t*t)
			s = t * c
		}
		rotate(finalA, V, p, q, c, s)
	}

	// Extract eigenvalues from diagonal
	eigenvalues = make([]float64, n)
	for i := 0; i < n; i++ {
		eigenvalues[i] = finalA[i][i]
	}
	eigenvectors = V

	// Normalize eigenvectors
	for j := 0; j < n; j++ {
		norm := 0.0
		for i := 0; i < n; i++ {
			norm += eigenvectors[i][j] * eigenvectors[i][j]
		}
		norm = math.Sqrt(norm)
		for i := 0; i < n; i++ {
			eigenvectors[i][j] /= norm
		}
	}

	// Sort eigenvalues and eigenvectors by descending eigenvalue
	for i := 0; i < n-1; i++ {
		maxIdx := i
		for j := i + 1; j < n; j++ {
			if eigenvalues[j] > eigenvalues[maxIdx] {
				maxIdx = j
			}
		}
		if maxIdx != i {
			eigenvalues[i], eigenvalues[maxIdx] = eigenvalues[maxIdx], eigenvalues[i]
			for k := 0; k < n; k++ {
				eigenvectors[k][i], eigenvectors[k][maxIdx] = eigenvectors[k][maxIdx], eigenvectors[k][i]
			}
		}
	}

	return
}

// Apply Jacobi rotation to matrices A and V
func rotate(A, V [][]float64, p, q int, c, s float64) {
	n := len(A)

	// Update A
	app := A[p][p]
	aqq := A[q][q]
	apq := A[p][q]

	A[p][p] = c*c*app - 2*s*c*apq + s*s*aqq
	A[q][q] = s*s*app + 2*s*c*apq + c*c*aqq
	A[p][q] = 0
	A[q][p] = 0

	for i := 0; i < n; i++ {
		if i != p && i != q {
			aip := A[i][p]
			aiq := A[i][q]
			A[i][p] = c*aip - s*aiq
			A[p][i] = A[i][p]
			A[i][q] = s*aip + c*aiq
			A[q][i] = A[i][q]
		}
	}

	// Update eigenvectors
	for i := 0; i < n; i++ {
		vip := V[i][p]
		viq := V[i][q]
		V[i][p] = c*vip - s*viq
		V[i][q] = s*vip + c*viq
	}
}

func main() {
	A := [][]float64{
		{4, 1, 2},
		{1, 3, 5},
		{2, 5, 6},
	}

	fmt.Println("Initial matrix A:")
	PrintMatrix("A =", A)

	eps := 1e-6
	maxIter := 10000
	eigenvalues, eigenvectors, finalA := JacobiEigen(A, eps, maxIter)

	fmt.Println("\nFinal diagonalized matrix A:")
	PrintMatrix("A =", finalA)

	fmt.Println("\nEigenvalues:")
	fmt.Println(eigenvalues)

	fmt.Println("\nEigenvectors (columns, normalized):")
	PrintMatrix("", eigenvectors)
}
