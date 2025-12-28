package main

import (
	"CM_lab03/LU/LU"
	"fmt"
)

// main demonstrates LU factorization and matrix inversion
func main() {
	A := [][]float64{
		{2, 3, 1},
		{4, 7, 2},
		{6, 8, 3},
	}

	LU.PrintMatrix("Matrix A:", A)

	L, U, ok := LU.LU(A)
	if !ok {
		fmt.Println("Matrix A is singular. Inverse does not exist.")
		return
	}

	LU.PrintMatrix("Matrix L:", L)
	LU.PrintMatrix("Matrix U:", U)

	Linv := LU.InverseLower(L)
	LU.PrintMatrix("Inverse of L:", Linv)

	Uinv := LU.InverseUpper(U)
	LU.PrintMatrix("Inverse of U:", Uinv)

	Ainv := LU.Mul(Uinv, Linv)
	LU.PrintMatrix("Inverse of A:", Ainv)
}
