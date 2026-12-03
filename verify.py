"""Verify the order-eight witness and the all-orders construction, using integers."""

from itertools import permutations
from math import comb, gcd


def hessenberg(n, lengths):
    """A part of length l corresponds to superdiagonal l-1 of value 2."""
    return [[1 if i == j + 1 else 2 if j - i + 1 in lengths else 0
             for j in range(n)] for i in range(n)]


def characteristic_by_permutations(matrix):
    """Leibniz expansion of det(xI-H) for a matrix with zero diagonal.

    Every surviving product is a monomial. Its degree is the number of
    fixed points; permutation inversions give the determinant sign.
    """
    n = len(matrix)
    if any(matrix[i][i] for i in range(n)):
        raise ValueError("This verifier expects a zero diagonal.")
    polynomial = [0] * (n + 1)
    for sigma in permutations(range(n)):
        degree = 0
        product = 1
        for i, j in enumerate(sigma):
            if i == j:
                degree += 1
            else:
                product *= -matrix[i][j]
                if product == 0:
                    break
        if product:
            inversions = sum(a > b for i, a in enumerate(sigma) for b in sigma[i+1:])
            polynomial[degree] += (-1)**inversions * product
    return polynomial


def toeplitz_polynomials(last_order, lengths):
    """Characteristic coefficients, in ascending order, for each leading minor."""
    polynomials = [[1]]
    for n in range(1, last_order + 1):
        current = [0] + polynomials[-1]
        for length in lengths:
            if length <= n:
                for k, coefficient in enumerate(polynomials[n - length]):
                    current[k] -= 2 * coefficient
        polynomials.append(current)
    return polynomials


def cototient_bound(n):
    # m = 3 * 2^(n-3) has phi(m) = 2^(n-3), hence m-phi(m) = 2^(n-2).
    if n < 4:
        raise ValueError("The bound requires n >= 4.")
    return 3 * 2**(n - 3)


def cototient(m):
    return m - sum(gcd(k, m) == 1 for k in range(1, m + 1))


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def sign_envelope(n, degree):
    """Bound the absolute coefficient by the larger of its two sign budgets."""
    totals = [int(n == degree), 0]
    for blocks in range(1, (n - degree) // 2 + 1):
        # Distribute the excess beyond two in each nonsingleton block,
        # then interleave these ordered blocks with the degree singleton blocks.
        choices = comb(n - degree - blocks - 1, blocks - 1) * comb(degree + blocks, blocks)
        totals[blocks % 2] += 2**blocks * choices
    return max(totals)


def main():
    witness_lengths = (2, 3, 7)
    bridge = toeplitz_polynomials(399, witness_lengths)
    witness = characteristic_by_permutations(hessenberg(8, witness_lengths))
    expected = [-8, -100, -56, 80, 60, -12, -14, 0, 1]
    check(witness == bridge[8] == expected, "The witness polynomial does not match.")
    first_occurrence = {}
    for m in range(1, cototient_bound(10) + 1):
        first_occurrence.setdefault(cototient(m), m)
    predicted = [first_occurrence[2**k] for k in range(9)]
    check(predicted == [2, 4, 6, 12, 24, 48, 96, 192, 384], "Cototient entries differ.")
    check(max(map(abs, witness)) == 100, "The order-eight check failed.")
    print("Order 8: ascending coefficients", witness)
    print("Height = 100; least integer with cototient 64 = 96.")

    # The three-superdiagonal family attains the height bound in every order through ten.
    exact = [2, 4, 6, 12, 24, 48, 100, 246, 488]
    for n, target in enumerate(exact, 2):
        upper = max(sign_envelope(n, degree) for degree in range(n + 1))
        check(upper == target == max(map(abs, bridge[n])), f"Order-{n} envelope failed.")
    print("Exact maximum heights for orders 2 to 10:", exact)

    for n in range(8, 400):
        check(max(map(abs, bridge[n])) > cototient_bound(n), f"Bridge fails at {n}.")
    print("Superdiagonals 1, 2 and 6 exceed the cototient bound at orders 8 through 399.")

    # In i^(-n) det(ixI-H_n) with part lengths 2 and 6, each long
    # part contributes +2. The value at x=1 is thus the sum of absolute
    # coefficients and bounds the height from below after division by n+1.
    mass = [1]
    for n in range(1, 15):
        mass.append(sum(weight * mass[n - length] for length, weight in ((1, 1), (2, 2), (6, 2))
                        if length <= n))
    for n, coefficients in enumerate(toeplitz_polynomials(14, (2, 6))):
        check(sum(map(abs, coefficients)) == mass[n], f"Coefficient mass fails at {n}.")

    # Multiply the base inequalities and the induction step for the lower
    # bound S_n >= (65/32)^n / 3 by their positive denominators.
    for n in range(6):
        check(3 * mass[n] * 32**n >= 65**n, f"Exponential base case fails at {n}.")
    check(32 * 65**5 + 2 * 32**2 * 65**4 + 2 * 32**6 > 65**6, "Mass induction fails.")
    check(8 * 65**400 > 9 * 401 * 64**400, "Exponential threshold fails at order 400.")
    # The ratio (65/64)^n/(n+1) increases from order n to n+1 when n>63,
    # because 65(n+1) - 64(n+2) = n-63.
    print("Superdiagonals 1 and 5: exponential mass bound and order-400 threshold verified.")


if __name__ == "__main__":
    main()
