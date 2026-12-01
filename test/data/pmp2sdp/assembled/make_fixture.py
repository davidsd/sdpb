#!/usr/bin/env python3
"""Writes the inputs of pmp2sdp's "assembled part" test (docs/Assembled_Parts.md): a 1x1 continuum part with three slots
(derivatives (0,0), (1,0), (2,0) of one chunk) assembled from stored functions, and the same part computed here, exactly.

  stores/R/f0n0.store             function 0, stored at one node (node set "one"), poles -1 and -1/2
  stores/R/f1n0.store, f1n1.store function 1, stored at two nodes (node set "two"), pole -1
  part.plan3.json                 the plan: entry (0,0) = 1.0 F0 + 0.5 F1, shift 0, prefactor poles {-1, -1/2}
  part.bind3.json.in              the binding, with @DIR@ for this folder (the test writes it with the real path)
  template.json                   the part as "computed at the point": zero where the plan assembles (every entry here)
  objective.json                  the PMP's objective and normalization
  expected.json                   the whole PMP with the part's polynomials, from exact rational arithmetic

With shift 0 the factor b^s is 1, and every number (store coefficients m 2^e, weights 3/4 and 1/4, the terms' coefficients,
1/(m! n!)) is dyadic, so the expected coefficients are exact decimals:
  P_d(x) = [1.0 N0_d(x) + 0.5 (3/4 N1n0_d(x) + 1/4 N1n1_d(x)) (x + 1/2)] / (m! n!)
(function 1 lacks the prefactor's pole -1/2, so its numerator is multiplied by (x + 1/2)).
Run from any folder: python3 make_fixture.py
"""
import hashlib
import json
import os
import struct
from fractions import Fraction
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
DERIVS = [(0, 0), (1, 0), (2, 0)]


def exact_decimal(q):
    q = Fraction(q)
    d, a, b = q.denominator, 0, 0
    while d % 2 == 0:
        d //= 2; a += 1
    while d % 5 == 0:
        d //= 5; b += 1
    assert d == 1, q
    m = max(a, b)
    n = abs(q.numerator) * 10 ** m // q.denominator
    s = str(n).rjust(m + 1, '0')
    return ('-' if q < 0 else '') + s[:len(s) - m] + ('.' + s[len(s) - m:] if m else '')


def i64(v):
    return struct.pack('<q', v)


def integer(v):
    if -2 ** 63 <= v < 2 ** 63:
        return b'\x00' + i64(v)
    mag = abs(v).to_bytes((abs(v).bit_length() + 7) // 8, 'little')
    return (b'\x01' if v > 0 else b'\x02') + i64(len(mag)) + mag


def store(numerators, poles):
    """numerators: {(m, n): [(mantissa, exponent), ...]} from the constant term up; poles: [(Fraction, multiplicity)]"""
    out = b'TEST' + i64(len(numerators))
    for (m, n), coeffs in sorted(numerators.items()):
        out += i64(m) + i64(n) + i64(len(coeffs))
        for man, e in coeffs:
            out += integer(man) + i64(e)
    out += i64(len(poles))
    for q, occ in poles:
        out += integer(q.numerator) + integer(q.denominator) + i64(occ)
    return out


def value(coeffs):
    return [Fraction(man) * Fraction(2) ** e for man, e in coeffs]


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pscale(a, s):
    return [s * c for c in a]


def pmul_linear(a, r):
    """a(x) (x + r)"""
    out = [Fraction(0)] * (len(a) + 1)
    for i, c in enumerate(a):
        out[i] += r * c
        out[i + 1] += c
    return out


def main():
    # numerators: (mantissa, exponent) pairs, degree 3 (4 coefficients), none small
    N = {
        'f0n0': {(0, 0): [(5, -2), (-3, -1), (7, -3), (3, -2)],
                 (1, 0): [(-9, -3), (1, 0), (5, -4), (-1, -1)],
                 (2, 0): [(3, 0), (-7, -2), (1, -1), (11, -4)]},
        'f1n0': {(0, 0): [(1, 0), (13, -4), (-5, -3), (1, -2)],
                 (1, 0): [(-3, -2), (7, -3), (9, -4), (1, -1)],
                 (2, 0): [(5, -1), (-1, -2), (3, -3), (-7, -4)]},
        'f1n1': {(0, 0): [(-7, -3), (1, -1), (3, -1), (-5, -4)],
                 (1, 0): [(11, -3), (-1, 0), (1, -3), (3, -3)],
                 (2, 0): [(1, -2), (9, -3), (-3, -2), (1, 0)]},
    }
    poles = {'f0n0': [(Fraction(-1), 1), (Fraction(-1, 2), 1)], 'f1n0': [(Fraction(-1), 1)], 'f1n1': [(Fraction(-1), 1)]}
    os.makedirs(os.path.join(HERE, 'stores', 'R'), exist_ok=True)
    for name in N:
        with open(os.path.join(HERE, 'stores', 'R', name + '.store'), 'wb') as fh:
            fh.write(store(N[name], poles[name]))

    prefactor = {'base': '0.5', 'constant': '1', 'poles': ['-1', '-0.5']}
    plan = {'format': 'pmp-part-plan', 'version': 3,
            'part': {'index': 0, 'name': 'assembled_test', 'kind': 'continuum'},
            'slots': 3, 'cost': 1, 'prefactor': prefactor, 'reducedPrefactor': prefactor,
            'groups': {'one': 1, 'two': 2},
            'derivative_sets': [[list(d) for d in DERIVS]],
            'functions': [
                {'id': 'F0', 'label': 'function 0, one node', 'group': 'one', 'root': 'R', 'files': ['f0n0.store'],
                 'shift': '0'},
                {'id': 'F1', 'label': 'function 1, two nodes', 'group': 'two', 'root': 'R',
                 'files': ['f1n0.store', 'f1n1.store'], 'shift': '0'}],
            'chunks': [{'index': 0, 'slot0': 0, 'derivatives': 0,
                        'entries': [{'r': 0, 'c': 0, 'terms': [[0, '1.0'], [1, '0.5']]}]}]}
    plan_text = json.dumps(plan, indent=1) + '\n'
    with open(os.path.join(HERE, 'part.plan3.json'), 'w') as fh:
        fh.write(plan_text)
    binding = {'format': 'pmp-part-binding', 'version': 3,
               'plan': '@DIR@/part.plan3.json', 'plan_sha256': hashlib.sha256(plan_text.encode()).hexdigest(),
               'numeric': '@DIR@/template.json', 'roots': {'R': '@DIR@/stores/R'},
               'weights': {'one': ['1/1'], 'two': ['3/4', '1/4']}, 'precision': 832}
    with open(os.path.join(HERE, 'part.bind3.json.in'), 'w') as fh:
        fh.write(json.dumps(binding, indent=1) + '\n')
    with open(os.path.join(HERE, 'template.json'), 'w') as fh:
        json.dump({'PositiveMatrixWithPrefactorArray': [
            {'prefactor': prefactor, 'polynomials': [[[['0'], ['0'], ['0']]]]}]}, fh, indent=1)
        fh.write('\n')
    objective = {'objective': ['0', '1', '-0.5'], 'normalization': ['1', '0.25', '0.125']}
    with open(os.path.join(HERE, 'objective.json'), 'w') as fh:
        json.dump(objective, fh, indent=1)
        fh.write('\n')

    # the expected part, exactly
    comps = []
    for (m, n) in DERIVS:
        f0 = value(N['f0n0'][(m, n)])
        f1 = padd(pscale(value(N['f1n0'][(m, n)]), Fraction(3, 4)), pscale(value(N['f1n1'][(m, n)]), Fraction(1, 4)))
        p = padd(pscale(f0, Fraction(1)), pscale(pmul_linear(f1, Fraction(1, 2)), Fraction(1, 2)))
        p = pscale(p, Fraction(1, factorial(m) * factorial(n)))
        comps.append([exact_decimal(c) for c in p])
    expected = dict(objective)
    expected['PositiveMatrixWithPrefactorArray'] = [
        {'prefactor': prefactor, 'reducedPrefactor': prefactor, 'polynomials': [[comps]]}]
    with open(os.path.join(HERE, 'expected.json'), 'w') as fh:
        json.dump(expected, fh, indent=1)
        fh.write('\n')


if __name__ == '__main__':
    main()
