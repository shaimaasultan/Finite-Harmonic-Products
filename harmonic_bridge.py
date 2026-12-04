"""Finite harmonic products and composite exclusion (Python 3.10+).

Author: shaimaa said soltan. Written and reviewed by GPT (OpenAI).
Run: python harmonic_bridge.py --cutoff 26 --center 12
All classification and product calculations use exact arithmetic.
"""

import argparse
import json
from fractions import Fraction
from math import isqrt, prod


def require_positive_integer(value):
    if type(value) is not int or value < 1:
        raise ValueError("expected a positive integer")


def f(coefficient, index):
    """The threshold sum at r=1."""
    if type(coefficient) is not int or type(index) is not int:
        raise ValueError("coefficient and index must be integers")
    if index < 2:
        raise ValueError("the sum index must be at least 2")
    return coefficient * (index - 2)


def partition(M):
    """Odd primes and distinct odd composites strictly below 2*M."""
    require_positive_integer(M)
    limit = 2 * M - 1
    composites = set()
    for d in range(3, isqrt(limit) + 1, 2):
        for b in range(d, limit // d + 1, 2):
            composites.add(f(d, b + 2))
    odds = set(range(3, 2 * M, 2))
    return odds - composites, composites


def binary_exponent(M):
    """P_M, stored instead of constructing the potentially large 2**P_M."""
    _, composites = partition(M)
    return M - 1 - len(composites)


def term_parameters(t):
    """Inclusive odd-prime/composite counts for denominator t >= 1."""
    require_positive_integer(t)
    primes, composites = partition((t + 1) // 2)
    return {"t": t, "odd_prime_count": len(primes),
            "odd_composite_count": len(composites),
            "binary_exponent": (t - 1) // 2}


def fraction_product(values):
    return prod(values, start=Fraction(1))


def exact_products(M):
    primes, composites = partition(M)
    E = fraction_product(Fraction(2*a-1, 2*a)
                         for a in range(1, M+1))
    Qp = fraction_product(Fraction(p-1, p) for p in primes)
    Qc = fraction_product(Fraction(c-1, c) for c in composites)
    D = fraction_product(Fraction(2*a+1, a) for a in range(1, M))
    U = fraction_product(Fraction(2*a+1, a+1) for a in range(1, M))
    return {"E": E, "Qp": Qp, "Qc": Qc, "D": D, "U": U}


def twin_center(M):
    """Inspect endpoints 2*M-1 and 2*M+1; includes the pair (3,5)."""
    require_positive_integer(M)
    if M < 2:
        raise ValueError("the center index M must be at least 2")
    exponent_change = binary_exponent(M+1) - binary_exponent(M-1)
    ratio = 2 ** exponent_change
    return {"center": 2*M, "endpoints": [2*M-1, 2*M+1],
            "binary_ratio": ratio, "both_prime": ratio == 4}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=26)
    parser.add_argument("--center", type=int, default=12)
    args = parser.parse_args()
    if args.cutoff < 2 or args.cutoff % 2:
        parser.error("cutoff must be an even integer at least 2")
    if args.center < 4 or args.center % 2:
        parser.error("center must be an even integer at least 4")
    M = args.cutoff // 2
    primes, composites = partition(M)
    products = exact_products(M)
    report = {
        "cutoff": args.cutoff,
        "odd_primes": sorted(primes),
        "odd_composites": sorted(composites),
        "P_M": len(primes), "C_M": len(composites),
        "B_M": 2 ** binary_exponent(M),
        "products": {key: str(val) for key, val in products.items()},
        "normalized_product": str(products["D"] * products["Qp"]
                                  * products["Qc"]),
        "twin_center": twin_center(args.center // 2),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
