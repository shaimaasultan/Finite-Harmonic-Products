"""Independent reproducibility checks for the companion paper."""

import cmath
import json
import math
from fractions import Fraction
from pathlib import Path
from harmonic_bridge import (binary_exponent, exact_products, f,
                             partition, term_parameters, twin_center)

counts = {}


def check(condition, label):
    if not condition:
        raise AssertionError(label)
    counts[label] = counts.get(label, 0) + 1


def close(actual, expected, label):
    check(abs(actual-expected) <= 2e-11 * max(1, abs(expected)), label)


# An independent Eratosthenes sieve, not multiplication-row membership.
limit = 2001
prime = bytearray([1]) * (limit + 1)
prime[:2] = bytes([0, 0])
for p in range(2, math.isqrt(limit) + 1):
    if prime[p]:
        for multiple in range(p*p, limit+1, p):
            prime[multiple] = 0

for M in range(1, 1001):
    primes, composites = partition(M)
    expected = {t for t in range(3, 2*M, 2) if prime[t]}
    check(primes == expected, 'prime_sets_against_sieve')
    check(composites == set(range(3, 2*M, 2)) - expected,
          'distinct_composite_sets_against_sieve')
    check(len(primes) + len(composites) == M-1, 'count_partition')
    check(binary_exponent(M) == len(expected), 'binary_exponents')
    if M >= 2:
        step = binary_exponent(M) - binary_exponent(M-1)
        check(step == int(bool(prime[2*M-1])), 'single_prime_increment')
        result = twin_center(M)
        expected_count = int(bool(prime[2*M-1])) + int(bool(prime[2*M+1]))
        check(result['binary_ratio'] == 2**expected_count,
              'twin_ratio_against_sieve')
        check(result['both_prime'] == (expected_count == 2),
              'twin_classification_against_sieve')

for M in range(1, 101):
    v = exact_products(M)
    primes, composites = partition(M)
    O = v['Qp'] * v['Qc']
    check(v['E'] * O == Fraction(1, 2*M), 'reciprocal_product')
    check(v['D'] * O == 2**(M-1), 'normalized_odd2_product')
    check(v['U'] * O == Fraction(2**(M-1), M), 'normalized_odd1_product')
    check(v['D'] == M * v['U'], 'odd2_to_odd1_ratio')
    check(v['U'] == 2**M * v['E'], 'normalized_even_product')
    Dp = math.prod((Fraction(2*p, p-1) for p in primes), start=Fraction(1))
    Dc = math.prod((Fraction(2*c, c-1) for c in composites), start=Fraction(1))
    check(Dp * v['Qp'] == 2**len(primes), 'prime_normalized_product')
    check(Dc * v['Qc'] == 2**len(composites), 'composite_normalized_product')
    check(Dp * Dc == v['D'], 'split_normalization')
    check(Fraction(1, v['Qp']) == Fraction(1, 2**len(primes)) * Dp,
          'source_general_prime_reciprocal')
    check(Fraction(1, v['Qc']) == Fraction(1, 2**len(composites)) * Dc,
          'source_general_composite_reciprocal')
    numerator = 2**len(primes) * 2**len(composites)
    check(numerator / O == v['D'], 'source_2161_odd2')
    check(numerator / O == M * v['U'], 'source_2162_odd1')
    check(Fraction(numerator, 2**M) == Fraction(1, 2), 'source_217_half')
    check(Fraction(numerator, 2**(M-1)) == 1, 'source_218_one')
    check(v['U'] == Fraction(math.comb(2*M, M), 2**M),
          'odd1_binomial_closed_form')

for N in range(2, 102):
    for s in (1, 2, 3):
        A = math.prod((1-Fraction(1, m**s) for m in range(2, N+1)),
                      start=Fraction(1))
        K = math.prod((1-Fraction(1, c**s)
                       for c in range(2, N+1) if not prime[c]),
                      start=Fraction(1))
        euler = math.prod((Fraction(p**s, p**s-1)
                           for p in range(2, N+1) if prime[p]),
                          start=Fraction(1))
        check(K / A == euler, 'finite_euler_composite_cancellation')
        if s == 1:
            check(A == Fraction(1, N), 'all_integer_chain_at_one')
            check(euler == N*K, 'finite_euler_at_one')
            if N % 2 == 0:
                v = exact_products(N//2)
                check(euler == 2 / v['Qp'], 'euler_odd_prime_connection')
                check(euler == 2*N*v['E']*v['Qc'],
                      'euler_even_odd_composite_connection')

for t in range(1, 201):
    row = term_parameters(t)
    P, C = row['odd_prime_count'], row['odd_composite_count']
    exponent = row['binary_exponent']
    expected_P = sum(bool(prime[k]) for k in range(3, t+1, 2))
    check(P == expected_P, 'termwise_prime_parameters')
    check(P + C == exponent, 'termwise_count_partition')
    term = Fraction(2**(P+C), 2**exponent * t)
    check(term == Fraction(1, t), 'termwise_binary_harmonic_weight')
    j = t - 2
    check(exponent == (j+1)//2 and j+2 == t,
          'negative_index_endpoints_and_exponent')
    # Positive inner term squared: exactly 2 times the harmonic term squared.
    inner_squared = Fraction(2**(2*(P+C)+1), 2**(2*exponent)*t*t)
    check(inner_squared * Fraction(1, 2) == term*term,
          'sine_extraction_squared_exact')
    inner_float = 2**(P+C) / (2**(exponent-0.5) * t)
    close(math.sin(math.pi/4) * inner_float, Fraction(1, t),
          'sine_extraction_numerical')

for L in range(1, 101):
    actual = sum((Fraction(2**(term_parameters(j+2)['odd_prime_count']
                              + term_parameters(j+2)['odd_composite_count']),
                           2**((j+1)//2) * (j+2))
                  for j in range(-1, L-1)), start=Fraction(0))
    expected = sum((Fraction(1, t) for t in range(1, L+1)),
                   start=Fraction(0))
    check(actual == expected, 'reindexed_finite_harmonic_sums')

v = exact_products(13)
for key, expected in {'Qp': Fraction(221184, 676039),
                      'Qc': Fraction(512, 675),
                      'D': Fraction(16900975, 1024),
                      'U': Fraction(16900975, 13312)}.items():
    check(v[key] == expected, 'cutoff_26_source_values')
check(partition(50)[1].__contains__(45), 'duplicate_product_45_present')

for d in range(2, 30):
    for b in range(2, 30):
        check(f(d, b+2) == d*b, 'sum_factor_witness')
for q in range(1, 101):
    for sign in (-1, 1):
        close(cmath.exp(1j*math.pi*(6*q+sign)/6),
              (-1)**q * cmath.exp(sign*1j*math.pi/6),
              'relative_angle_classes')
for m in range(2, 201):
    s = Fraction(m-1, m)
    phase = cmath.exp(-1j*math.log(float(s)))
    close(cmath.exp(-1j*cmath.log(phase)), Fraction(m, m-1),
          'individual_reciprocal_complex_power')
u = cmath.exp(1j*math.pi/6)
for exponent in range(16):
    close(cmath.exp((-6j*exponent*math.log(2)/math.pi)*cmath.log(u)),
          2**exponent, 'binary_complex_power_representation')

for bad in (0, -1, 1.5, True):
    try:
        partition(bad)
    except ValueError:
        check(True, 'invalid_cutoff_index_rejected')
    else:
        raise AssertionError(('invalid argument accepted', bad))

report = {
    'status': 'passed', 'checks': counts,
    'total_checks': sum(counts.values()),
    'independent_sieve_limit': limit,
    'partition_cutoff_indices_M': [1, 1000],
    'exact_product_indices_M': [1, 100],
    'twin_center_indices_M': [2, 1000],
    'termwise_denominators': [1, 200],
    'reindexed_partial_sum_limits': [1, 100],
    'finite_euler_cutoffs': [2, 101],
    'exact_euler_exponents': [1, 2, 3],
    'arithmetic': 'integer and Fraction; complex checks use a tolerance',
}
Path(__file__).with_name('verification_results.json').write_text(
    json.dumps(report, indent=2) + '\n', encoding='utf-8')
print(json.dumps(report, indent=2))
