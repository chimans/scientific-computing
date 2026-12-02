"""Numerical linear algebra verification suite."""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy import linalg, sparse
from scipy.sparse.linalg import cg, gmres, spsolve

RTOL = 1e-10
ATOL = 1e-12


@pytest.fixture
def matrix():
    """Symmetric positive-definite reference matrix."""
    return np.array(
        [
            [4.0, 1.0],
            [1.0, 3.0],
        ]
    )


# 01. Basic matrix operations


def test_matrix_operations(matrix):
    identity = np.eye(2)

    assert_allclose(matrix @ identity, matrix)
    assert_allclose(matrix.T, matrix)

    assert_allclose(
        matrix @ matrix,
        [[17, 7], [7, 10]],
    )


# 02. Determinant


def test_determinant(matrix):
    assert np.linalg.det(matrix) == pytest.approx(11.0)


# 03. Matrix inverse


def test_inverse(matrix):
    inverse = np.linalg.inv(matrix)

    assert_allclose(
        matrix @ inverse,
        np.eye(2),
        rtol=RTOL,
        atol=ATOL,
    )

    assert_allclose(
        inverse,
        np.array([[3, -1], [-1, 4]]) / 11,
        rtol=RTOL,
        atol=ATOL,
    )


# 04. Eigenvalues and eigenvectors


def test_eigendecomposition(matrix):
    values, vectors = np.linalg.eigh(matrix)

    expected = np.array(
        [
            (7 - np.sqrt(5)) / 2,
            (7 + np.sqrt(5)) / 2,
        ]
    )

    assert_allclose(values, expected)

    assert_allclose(
        matrix @ vectors,
        vectors @ np.diag(values),
        rtol=RTOL,
        atol=ATOL,
    )

    assert_allclose(
        vectors.T @ vectors,
        np.eye(2),
        atol=ATOL,
    )


# 05. LU decomposition


def test_lu_decomposition(matrix):
    p, lower, upper = linalg.lu(matrix)

    assert_allclose(
        p @ lower @ upper,
        matrix,
        rtol=RTOL,
        atol=ATOL,
    )

    assert_allclose(lower, np.tril(lower))
    assert_allclose(upper, np.triu(upper))


# 06. QR decomposition


def test_qr_decomposition(matrix):
    q, r = linalg.qr(matrix)

    assert_allclose(q @ r, matrix, atol=ATOL)
    assert_allclose(q.T @ q, np.eye(2), atol=ATOL)
    assert_allclose(r, np.triu(r), atol=ATOL)


# 07. Cholesky decomposition


def test_cholesky_decomposition(matrix):
    lower = linalg.cholesky(matrix, lower=True)

    assert_allclose(
        lower @ lower.T,
        matrix,
        atol=ATOL,
    )

    assert_allclose(lower, np.tril(lower))
    assert np.all(np.diag(lower) > 0)


# 08. Singular value decomposition


def test_svd(matrix):
    u, singular_values, vh = linalg.svd(matrix)

    reconstructed = u @ np.diag(singular_values) @ vh

    assert_allclose(
        reconstructed,
        matrix,
        atol=ATOL,
    )

    assert_allclose(u.T @ u, np.eye(2), atol=ATOL)
    assert_allclose(vh @ vh.T, np.eye(2), atol=ATOL)

    assert np.all(singular_values >= 0)


# 09. Linear systems


def test_linear_system(matrix):
    expected = np.array([1.0, 2.0])
    b = matrix @ expected

    solution = linalg.solve(matrix, b)

    assert_allclose(solution, expected, atol=ATOL)
    assert_allclose(matrix @ solution, b, atol=ATOL)


# 10. Sparse matrices


def test_sparse_matrix():
    size = 100

    a = sparse.diags(
        [-1.0, 4.0, -1.0],
        offsets=[-1, 0, 1],
        shape=(size, size),
        format="csr",
    )

    assert a.nnz == 3 * size - 2

    expected = np.ones(size)
    b = a @ expected

    solution = spsolve(a, b)

    assert_allclose(
        solution,
        expected,
        rtol=RTOL,
        atol=ATOL,
    )


# 11. Condition number


def test_condition_number():
    identity = np.eye(3)
    ill_conditioned = np.diag([1.0, 1e-4, 1e-8])

    assert np.linalg.cond(identity) == pytest.approx(1.0)

    assert np.linalg.cond(ill_conditioned) == pytest.approx(1e8)


# 12. Numerical sensitivity


def test_numerical_sensitivity():
    a = np.diag([1.0, 1e-8])

    b = np.array([1.0, 1e-8])
    perturbation = np.array([0.0, 1e-10])

    x = np.linalg.solve(a, b)
    perturbed_x = np.linalg.solve(a, b + perturbation)

    relative_input_error = np.linalg.norm(perturbation) / np.linalg.norm(b)

    relative_output_error = np.linalg.norm(perturbed_x - x) / np.linalg.norm(x)

    assert relative_output_error > 1e6 * relative_input_error


# 13. Krylov subspaces


def test_krylov_subspace():
    a = np.diag([1.0, 2.0, 3.0])
    b = np.ones(3)

    krylov = np.column_stack(
        [
            b,
            a @ b,
            a @ a @ b,
        ]
    )

    expected = np.array(
        [
            [1.0, 1.0, 1.0],
            [1.0, 2.0, 4.0],
            [1.0, 3.0, 9.0],
        ]
    )

    assert_allclose(krylov, expected)
    assert np.linalg.matrix_rank(krylov) == 3


# 14. Conjugate Gradient


def test_conjugate_gradient():
    size = 100

    a = sparse.diags(
        [-1.0, 4.0, -1.0],
        offsets=[-1, 0, 1],
        shape=(size, size),
        format="csr",
    )

    expected = np.ones(size)
    b = a @ expected

    solution, info = cg(
        a,
        b,
        rtol=RTOL,
        atol=ATOL,
        maxiter=1000,
    )

    assert info == 0

    relative_residual = np.linalg.norm(a @ solution - b) / np.linalg.norm(b)

    assert relative_residual <= RTOL

    assert_allclose(
        solution,
        expected,
        rtol=1e-8,
        atol=1e-10,
    )


# 15. GMRES


def test_gmres():
    size = 100

    a = sparse.diags(
        [-1.0, 4.0, -0.5],
        offsets=[-1, 0, 1],
        shape=(size, size),
        format="csr",
    )

    expected = np.ones(size)
    b = a @ expected

    solution, info = gmres(
        a,
        b,
        rtol=RTOL,
        atol=ATOL,
        restart=20,
        maxiter=100,
    )

    assert info == 0

    relative_residual = np.linalg.norm(a @ solution - b) / np.linalg.norm(b)

    assert relative_residual <= RTOL

    assert_allclose(
        solution,
        expected,
        rtol=1e-8,
        atol=1e-10,
    )
