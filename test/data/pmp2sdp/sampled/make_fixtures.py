#!/usr/bin/env python3
"""Writes the two inputs of pmp2sdp's "sampledValues" test from ../encoding_points/pmp.json:

  polynomials.json  the PMP with one zero component, with explicit samplePoints in every block
  sampled.json      the same blocks given by sampledValues: P^{rc}_n(x_k) at those points instead of the polynomials

The points are x_k = (2k + 1) / 8, k = 0 .. degree (degree: the block's largest). The coefficients and the points are exact
decimals, so every value is an exact decimal and is written with all its digits: the two inputs describe the same PMP exactly.
Run from any folder: python3 make_fixtures.py
"""
import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def exact_decimal(q):
    """q, a fraction whose denominator has no prime factors but 2 and 5, as an exact decimal string."""
    q = Fraction(q)
    d, a, b = q.denominator, 0, 0
    while d % 2 == 0:
        d //= 2; a += 1
    while d % 5 == 0:
        d //= 5; b += 1
    if d != 1:
        raise ValueError('not a finite decimal')
    m = max(a, b)
    n = abs(q.numerator) * 10 ** m // q.denominator
    s = str(n).rjust(m + 1, '0')
    return ('-' if q < 0 else '') + s[:len(s) - m] + ('.' + s[len(s) - m:] if m else '')


def main():
    with open(os.path.join(HERE, '..', 'encoding_points', 'pmp.json')) as fh:
        pmp = json.load(fh)
    # The working basis mixes other components into this empty one.
    pmp['PositiveMatrixWithPrefactorArray'][-2]['polynomials'][0][0][-1] = ['0']
    poly = json.loads(json.dumps(pmp))
    samp = json.loads(json.dumps(pmp))
    for bp, bs in zip(poly['PositiveMatrixWithPrefactorArray'], samp['PositiveMatrixWithPrefactorArray']):
        P = bp['polynomials']
        degree = max(len(c) - 1 for row in P for col in row for c in col)
        points = [Fraction(2 * k + 1, 8) for k in range(degree + 1)]
        bp['samplePoints'] = [exact_decimal(x) for x in points]
        bs['samplePoints'] = list(bp['samplePoints'])
        values = []
        for row in P:
            vrow = []
            for col in row:
                vcol = []
                for coeffs in col:
                    cs = [Fraction(c) for c in coeffs]
                    if all(c == 0 for c in cs):
                        vcol.append([])
                        continue
                    vcol.append([exact_decimal(sum(c * x ** i for i, c in enumerate(cs))) for x in points])
                vrow.append(vcol)
            values.append(vrow)
        del bs['polynomials']
        bs['sampledValues'] = values
    for name, d in (('polynomials.json', poly), ('sampled.json', samp)):
        with open(os.path.join(HERE, name), 'w') as fh:
            json.dump(d, fh, indent=1)
            fh.write('\n')


if __name__ == '__main__':
    main()
