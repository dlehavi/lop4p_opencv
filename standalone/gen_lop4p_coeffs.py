#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (C) 2026 David Lehavi and Brian Osserman
"""Generate the straight-line C++ that evaluates the coefficients of the quadratics of
D. Lehavi and B. Osserman, "A polynomial formula for the perspective four points problem"
(International Journal of Computer Vision 134, 133 (2026); arXiv:2501.13058).

Two files are written:

  lop4p_q0_coeffs.inl   X00, X01, X02: the coefficients of Q0 (303 nodes). solveScales evaluates
                        this once on four lanes, one lane per quadratic of a configuration.
  lop4p_all_coeffs.inl  the coefficients of all four quadratics Q0, Q1, Q2, Q3 of a configuration
                        in one graph with shared subexpressions (see the count printed by this
                        script; four separate evaluations of Q0 take 4 * 303 = 1212).
                        solveScalesBatch uses it when compiled with LOP4P_BATCH_SHARED_GRAPH.

The polynomials are embedded below: Q0 as printed in Appendix B of the paper, Q3 as in the library
published with the paper. Q1 and Q2 are Q0 with the indices 0, 1, 2 shifted cyclically, as the paper
defines them. The evaluation graph is built by a
Horner-style recursion (node = variable * child0 + child1), as in the authors' reference
implementation, with these changes:
  * repeated sub-polynomials are recognised by a canonical (sorted) key;
  * one table of shared nodes serves all the polynomials of a file;
  * the variable factored out at each step is the one occurring at its top degree in the most
    terms, ties broken by a fixed order found by a random search over orders
    (the paper's Remark 6.1 reports 113 + 150 + 122 = 385 nodes for Q0 with separate graphs).

Checks made before the code is written, all in exact rational arithmetic at random points:
  * each graph against its polynomials;
  * the formulas against geometry: for consistent data, the true squared depths are roots of
    Q0, Q1, Q2, of the paper's Q3, and of the formula solveScales uses for point 3 (Q0 after
    exchanging the roles of points 0 and 3).

Usage: python3 gen_lop4p_coeffs.py lop4p_q0_coeffs.inl lop4p_all_coeffs.inl
"""
import random
import re
import sys
from fractions import Fraction

# Coefficients of Q0 from Appendix B of the paper (output of the Singular code in Appendix A).
X0 = [
    (
        "c0^2a0b1d0d1-2c0c1a0b1d0d1+c1^2a0b1d0d1+c0^2a1b1d0d1-2c0c1a1b1d0d1+c1^2a1b1d0d1-c0^2a2b1d0"
        "d1+2c0c1a2b1d0d1-c1^2a2b1d0d1+2c0a0a2b1d0d1-2c1a0a2b1d0d1+2c0a1a2b1d0d1-2c1a1a2b1d0d1-2c0a"
        "2^2b1d0d1+2c1a2^2b1d0d1+a0a2^2b1d0d1+a1a2^2b1d0d1-a2^3b1d0d1-c0^2a0b1b2d2+2c0c1a0b1b2d2-c1"
        "^2a0b1b2d2-c0a0^2b1b2d2+c1a0^2b1b2d2+c0^2a1b1b2d2-2c0c1a1b1b2d2+c1^2a1b1b2d2+2c0a0a1b1b2d2"
        "-2c1a0a1b1b2d2-c0a1^2b1b2d2+c1a1^2b1b2d2+c0^2a2b1b2d2-2c0c1a2b1b2d2+c1^2a2b1b2d2-a0^2a2b1b"
        "2d2+2a0a1a2b1b2d2-a1^2a2b1b2d2+c0a2^2b1b2d2-c1a2^2b1b2d2+a0a2^2b1b2d2-a1a2^2b1b2d2-2c0^2a1"
        "d0^2d2+4c0c1a1d0^2d2-2c1^2a1d0^2d2+2a1a2^2d0^2d2-c0a0^2b1b2-c1a0^2b1b2+2c0a0a1b1b2+2c1a0a1"
        "b1b2-c0a1^2b1b2-c1a1^2b1b2+2c0a0a2b1b2+2c1a0a2b1b2+a0^2a2b1b2-2c0a1a2b1b2-2c1a1a2b1b2-2a0a"
        "1a2b1b2+a1^2a2b1b2-c0a2^2b1b2-c1a2^2b1b2-2a0a2^2b1b2+2a1a2^2b1b2+a2^3b1b2+4c0a1a2d0^2+4c1a"
        "1a2d0^2-4a1a2^2d0^2-4c0a0a2d0d1-4c0a1a2d0d1+4c0a2^2d0d1+2c0a0^2b2d2-4c0a0a1b2d2+2c0a1^2b2d"
        "2-2c0a2^2b2d2"
    ),
    (
        "-4c0a0b0b1d0d1+4c1a0b0b1d0d1-4c0a1b0b1d0d1+4c1a1b0b1d0d1+4c0a2b0b1d0d1-4c1a2b0b1d0d1-4a0a2"
        "b0b1d0d1-4a1a2b0b1d0d1+4a2^2b0b1d0d1-2c0^2b0b1b2d2+4c0c1b0b1b2d2-2c1^2b0b1b2d2+2a0^2b0b1b2"
        "d2-4a0a1b0b1b2d2+2a1^2b0b1b2d2-4c0a2b0b1b2d2+4c1a2b0b1b2d2-4a0a2b0b1b2d2+4a1a2b0b1b2d2+2c0"
        "^2b0d0^2d2-4c0c1b0d0^2d2+2c1^2b0d0^2d2+4c0a1b0d0^2d2-4c1a1b0d0^2d2-4a1a2b0d0^2d2-2a2^2b0d0"
        "^2d2+2c0^2b1d1^2d2-4c0c1b1d1^2d2+2c1^2b1d1^2d2+4c0a0b1d1^2d2-4c1a0b1d1^2d2+4a0a2b1d1^2d2-2"
        "a2^2b1d1^2d2-4c0^2d0d1d2^2+8c0c1d0d1d2^2-4c1^2d0d1d2^2+4a0a2d0d1d2^2+4a1a2d0d1d2^2+2c0^2b2"
        "d2^3-4c0c1b2d2^3+2c1^2b2d2^3-2a0^2b2d2^3+4a0a1b2d2^3-2a1^2b2d2^3-4c0a0b0b1b2-4c1a0b0b1b2+4"
        "c0a1b0b1b2+4c1a1b0b1b2+4c0a2b0b1b2+4c1a2b0b1b2+4a0a2b0b1b2-4a1a2b0b1b2-4a2^2b0b1b2-4c0a1b0"
        "d0^2-4c1a1b0d0^2-4c0a2b0d0^2-4c1a2b0d0^2+4a1a2b0d0^2+4a2^2b0d0^2+4c0a0b0d0d1+4c0a1b0d0d1-4"
        "c0a2b0d0d1+4a0a2b0d0d1+4a1a2b0d0d1-4a2^2b0d0d1-4c1a0b1d0d1-4c1a1b1d0d1+4c1a2b1d0d1+4a0a2b1"
        "d0d1+4a1a2b1d0d1-4a2^2b1d0d1+4c0a0b1d1^2+4c1a0b1d1^2-4c0a2b1d1^2-4c1a2b1d1^2-4a0a2b1d1^2+4"
        "a2^2b1d1^2+4c0a0b0b2d2-2a0^2b0b2d2-4c0a1b0b2d2+4a0a1b0b2d2-2a1^2b0b2d2+4c0a2b0b2d2+2a2^2b0"
        "b2d2+4c1a0b1b2d2-2a0^2b1b2d2-4c1a1b1b2d2+4a0a1b1b2d2-2a1^2b1b2d2-4c1a2b1b2d2+2a2^2b1b2d2+8"
        "c1a1d0^2d2+8c0a2d0d1d2+8c1a2d0d1d2-8a0a2d0d1d2-8a1a2d0d1d2-8c0a0d1^2d2+4a0^2b2d2^2-8a0a1b2"
        "d2^2+4a1^2b2d2^2-4c0a2b2d2^2-4c1a2b2d2^2"
    ),
    (
        "4a0b0^2b1d0d1+4a1b0^2b1d0d1-4a2b0^2b1d0d1+4c0b0^2b1b2d2-4c1b0^2b1b2d2+4a0b0^2b1b2d2-4a1b0^"
        "2b1b2d2-4c0b0^2d0^2d2+4c1b0^2d0^2d2+4a2b0^2d0^2d2-4c0b0b1d1^2d2+4c1b0b1d1^2d2-8a0b0b1d1^2d"
        "2+4a2b0b1d1^2d2+8c0b0d0d1d2^2-8c1b0d0d1d2^2-4a0b0d0d1d2^2-4a1b0d0d1d2^2-4a2b0d0d1d2^2-4c0b"
        "0b2d2^3+4c1b0b2d2^3-4a0b0b2d2^3+4a1b0b2d2^3+8a0d1^2d2^3-4c0b0^2b1b2-4c1b0^2b1b2+4a2b0^2b1b"
        "2+4c0b0^2d0^2+4c1b0^2d0^2-4a2b0^2d0^2-4a0b0^2d0d1-4a1b0^2d0d1+4a2b0^2d0d1-4a0b0b1d0d1-4a1b"
        "0b1d0d1+4a2b0b1d0d1+4c0b0b1d1^2+4c1b0b1d1^2-4a2b0b1d1^2-4a0b0^2b2d2+4a1b0^2b2d2-4a2b0^2b2d"
        "2+8c1b0b1b2d2-4a0b0b1b2d2+4a1b0b1b2d2-4a2b0b1b2d2-8c1b0d0^2d2-8c0b0d0d1d2-8c1b0d0d1d2+8a0b"
        "0d0d1d2+8a1b0d0d1d2+8a0b0d1^2d2-8c1b1d1^2d2+8a0b1d1^2d2+4c0b0b2d2^2+4c1b0b2d2^2+8a0b0b2d2^"
        "2-8a1b0b2d2^2+4a2b0b2d2^2+16c1d0d1d2^2-16a0d1^2d2^2-8c1b2d2^3"
    ),
]

# Coefficients of Q3 (the quadratic in z3^2), as in the library published with the paper.
X3 = [
    (
        "c0^2c1b0b1b2+c0c1^2b0b1b2-c0^2c2b0b1b2+c1^2c2b0b1b2-c0c2^2b0b1b2-c1c2^2b0b1b2+c0^2a1b0b1b2"
        "-c1^2a1b0b1b2+2c0c2a1b0b1b2+2c1c2a1b0b1b2-c0a1^2b0b1b2-c1a1^2b0b1b2-c0^2a2b0b1b2-2c0c1a2b0"
        "b1b2-2c1c2a2b0b1b2+c2^2a2b0b1b2+2c1a1a2b0b1b2-2c2a1a2b0b1b2+a1^2a2b0b1b2+c0a2^2b0b1b2+c2a2"
        "^2b0b1b2-a1a2^2b0b1b2-c0^3b0b1d1-2c0^2c1b0b1d1-c0c1^2b0b1d1+c0^2c2b0b1d1+2c0c1c2b0b1d1+c1^"
        "2c2b0b1d1+c0^2a1b0b1d1+2c0c1a1b0b1d1+c1^2a1b0b1d1+2c0^2a2b0b1d1+2c0c1a2b0b1d1-2c0c2a2b0b1d"
        "1-2c1c2a2b0b1d1-2c0a1a2b0b1d1-2c1a1a2b0b1d1-c0a2^2b0b1d1+c2a2^2b0b1d1+a1a2^2b0b1d1+2c0^2c2"
        "b1d1^2-2c1^2c2b1d1^2+4c1c2a2b1d1^2-2c2a2^2b1d1^2+c0^3b0b2d2-c0^2c1b0b2d2+2c0^2c2b0b2d2-2c0"
        "c1c2b0b2d2+c0c2^2b0b2d2-c1c2^2b0b2d2-2c0^2a1b0b2d2+2c0c1a1b0b2d2-2c0c2a1b0b2d2+2c1c2a1b0b2"
        "d2+c0a1^2b0b2d2-c1a1^2b0b2d2-c0^2a2b0b2d2-2c0c2a2b0b2d2-c2^2a2b0b2d2+2c0a1a2b0b2d2+2c2a1a2"
        "b0b2d2-a1^2a2b0b2d2-4c0^2c2d1^2d2+4c0c1c2d1^2d2+4c0c2a2d1^2d2-2c0^2c1b2d2^2+2c1c2^2b2d2^2-"
        "4c1c2a1b2d2^2+2c1a1^2b2d2^2+4c0^2c1d1d2^2-4c0c1c2d1d2^2-4c0c1a1d1d2^2"
    ),
    (
        "-4c0c1b0b1b2-2c1^2b0b1b2+4c0c2b0b1b2+2c2^2b0b1b2-4c0a1b0b1b2-4c2a1b0b1b2+2a1^2b0b1b2+4c0a2"
        "b0b1b2+4c1a2b0b1b2-2a2^2b0b1b2+4c0^2b0b1d1+4c0c1b0b1d1-4c0c2b0b1d1-4c1c2b0b1d1-4c0a1b0b1d1"
        "-4c1a1b0b1d1-4c0a2b0b1d1+4c2a2b0b1d1+4a1a2b0b1d1-2c0^2b1d1^2+2c1^2b1d1^2-4c0c2b1d1^2+4c1c2"
        "b1d1^2-4c1a2b1d1^2-4c2a2b1d1^2+2a2^2b1d1^2-4c0^2b0b2d2+4c0c1b0b2d2-4c0c2b0b2d2+4c1c2b0b2d2"
        "+4c0a1b0b2d2-4c1a1b0b2d2+4c0a2b0b2d2+4c2a2b0b2d2-4a1a2b0b2d2+4c0^2d1^2d2-4c0c1d1^2d2+4c0c2"
        "d1^2d2-4c1c2d1^2d2-4c0a2d1^2d2-4c2a2d1^2d2+2c0^2b2d2^2+4c0c1b2d2^2-4c1c2b2d2^2-2c2^2b2d2^2"
        "+4c1a1b2d2^2+4c2a1b2d2^2-2a1^2b2d2^2-4c0^2d1d2^2-4c0c1d1d2^2+4c0c2d1d2^2+4c1c2d1d2^2+4c0a1"
        "d1d2^2+4c1a1d1d2^2-2c0^2b0b1+2c1^2b0b1+4c0a1b0b1+4c1a1b0b1-4c1a2b0b1-4a1a2b0b1+2a2^2b0b1+2"
        "c0^2b0b2-2c2^2b0b2+4c2a1b0b2-2a1^2b0b2-4c0a2b0b2-4c2a2b0b2+4a1a2b0b2+2c1^2b1b2-2c2^2b1b2+4"
        "c2a1b1b2-2a1^2b1b2-4c1a2b1b2+2a2^2b1b2-4c0^2b0d1+4c0c2b0d1+4c0a1b0d1+4c0a2b0d1-4c2a2b0d1-4"
        "a1a2b0d1-4c1^2b1d1+4c0c2b1d1+4c0a1b1d1+8c1a2b1d1-4a2^2b1d1+8c2a2d1^2+4c0^2b0d2-4c0c1b0d2-4"
        "c0a1b0d2+4c1a1b0d2-4c0a2b0d2+4a1a2b0d2-4c0c1b2d2+4c2^2b2d2-8c2a1b2d2+4a1^2b2d2-4c0a2b2d2+8"
        "c0c1d1d2-8c0c2d1d2-8c0a1d1d2+8c0a2d1d2-8c1a1d2^2"
    ),
    (
        "4c1b0b1b2-4c2b0b1b2+4a1b0b1b2-4a2b0b1b2-4c0b0b1d1+4c2b0b1d1+4a1b0b1d1+4c0b1d1^2-4c1b1d1^2+"
        "4a2b1d1^2+4c0b0b2d2-4c1b0b2d2-4a2b0b2d2-4c0d1^2d2+4c1d1^2d2+4a2d1^2d2-4c0b2d2^2+4c2b2d2^2-"
        "4a1b2d2^2+4c0d1d2^2-4c2d1d2^2-4a1d1d2^2+4c0b0b1-4c1b0b1-8a1b0b1+4a2b0b1-4c0b0b2+4c2b0b2-4a"
        "1b0b2+8a2b0b2-4c1b1b2+4c2b1b2-4a1b1b2+4a2b1b2+4c0b0d1-4c2b0d1-4a1b0d1-4c0b1d1+8c1b1d1-4c2b"
        "1d1-4a1b1d1-8a2b1d1-8a2d1^2-4c0b0d2+4c1b0d2+4a2b0d2+4c0b2d2+4c1b2d2-8c2b2d2+8a1b2d2+4a2b2d"
        "2-8c1d1d2+8c2d1d2+8a1d1d2-8a2d1d2+8a1d2^2+8a1b0-8a2b0+8a1b1-8a2b2+16a2d1-16a1d2"
    ),
]

BASES = "acbd"          # variable index = 3 * BASES.index(letter) + digit
NAMES = [f"{l}{i}" for l in BASES for i in range(3)]


def parse_poly(s):
    poly = {}
    for m in re.finditer(r"([+-]?)(\d*)((?:[acbd]\d(?:\^\d)?)+)", s):
        sign = -1 if m.group(1) == "-" else 1
        k = sign * (int(m.group(2)) if m.group(2) else 1)
        e = [0] * 12
        for f in re.finditer(r"([acbd])(\d)(?:\^(\d))?", m.group(3)):
            e[3 * BASES.index(f.group(1)) + int(f.group(2))] += int(f.group(3) or 1)
        e = tuple(e)
        assert e not in poly, "duplicate monomial"
        poly[e] = k
    # sanity: the regex consumed the whole string
    assert len(re.sub(r"([+-]?)(\d*)((?:[acbd]\d(?:\^\d)?)+)", "", s)) == 0
    return poly


PRIORITY_Q0 = [1, 3, 6, 11, 7, 9, 2, 8, 10, 5, 0, 4]     # 303 nodes
PRIORITY_ALL = [5, 3, 6, 10, 8, 7, 4, 1, 0, 9, 2, 11]   # 1004 nodes


class Dag:
    def __init__(self, rule="frequency", priority=PRIORITY_Q0):
        self.rule = rule
        self.priority = priority
        self.memo = {}     # canonical key -> node id
        self.nodes = []    # (var, mul_child, add_child or None); child = int node id or ('k', const)

    def build(self, terms):
        if len(terms) == 1:
            (e, k), = terms.items()
            if not any(e):
                return ("k", k)
        key = tuple(sorted(terms.items()))
        if key in self.memo:
            return self.memo[key]
        maxd = [max(e[i] for e in terms) for i in range(12)]
        cand = [i for i in range(12) if maxd[i] > 0]
        if self.rule == "original":
            # the original rule: smallest (max - min) degree spread, ties to the
            # later variable
            mind = [min(e[i] for e in terms) for i in range(12)]
            v = min(cand, key=lambda i: (maxd[i] - mind[i], -i))
        else:
            # factor out the variable that occurs at its top degree in the most
            # terms; ties by a fixed priority found by a random search over orders
            v = max(cand, key=lambda i: (sum(1 for e in terms if e[i] == maxd[i]),
                                         -self.priority[i]))
        top = maxd[v]
        mul, add = {}, {}
        for e, k in terms.items():
            if e[v] == top:
                e2 = list(e); e2[v] -= 1
                mul[tuple(e2)] = k
            else:
                add[e] = k
        m = self.build(mul)
        a = self.build(add) if add else None
        self.nodes.append((v, m, a))
        nid = len(self.nodes) - 1
        self.memo[key] = nid
        return nid

    def eval(self, root, x):
        vals = []
        for v, m, a in self.nodes:
            mv = Fraction(m[1]) if isinstance(m, tuple) else vals[m]
            av = 0 if a is None else (Fraction(a[1]) if isinstance(a, tuple) else vals[a])
            vals.append(x[v] * mv + av)
        return vals[root]


def eval_poly(poly, x):
    tot = Fraction(0)
    for e, k in poly.items():
        t = Fraction(k)
        for i, p in enumerate(e):
            if p:
                t *= x[i] ** p
        tot += t
    return tot


def operand(c, consts):
    if isinstance(c, tuple):
        consts.add(c[1])
        return f"K{'m' if c[1] < 0 else ''}{abs(c[1])}"
    return f"t{c}"


def emit(dag, out_path, comment, signature, results):
    consts = set()
    body = []
    for nid, (v, m, a) in enumerate(dag.nodes):
        x = f"in[{v}]"
        if isinstance(m, tuple) and m[1] == 1:
            expr = f"p4p_add({x}, {operand(a, consts)})" if a is not None else x
        elif isinstance(m, tuple) and m[1] == -1:
            expr = f"p4p_sub({operand(a, consts)}, {x})" if a is not None else f"p4p_neg({x})"
        elif a is None:
            expr = f"p4p_mul({x}, {operand(m, consts)})"
        else:
            expr = f"p4p_mad({x}, {operand(m, consts)}, {operand(a, consts)})"
        body.append(f"    const Lanes t{nid} = {expr};  // {NAMES[v]}")
    head = [
        "// SPDX-License-Identifier: Apache-2.0",
        "// Copyright (C) 2026 David Lehavi and Brian Osserman",
        "",
        "// Generated by gen_lop4p_coeffs.py -- do not edit.",
    ] + comment + [
        "// in[] = a0 a1 a2 c0 c1 c2 b0 b1 b2 d0 d1 d2. Lanes and the p4p_* functions: see Coeffs in lop4p.cpp.",
        signature,
        "{",
    ]
    for k in sorted(consts):
        name = f"K{'m' if k < 0 else ''}{abs(k)}"
        head.append(f"    const Lanes {name} = p4p_splat({float(k)!r});")
    tail = [f"    {target} = t{root};" for target, root in results] + ["}", ""]
    with open(out_path, "w") as f:
        f.write("\n".join(head + body + tail))


def shift_indices(poly, shift):
    """The polynomial with slot k of each letter holding variable (k + shift) % 3."""
    out = {}
    for e, k in poly.items():
        e2 = [0] * 12
        for i, p in enumerate(e):
            letter, digit = divmod(i, 3)
            e2[3 * letter + (digit + shift) % 3] = p
        out[tuple(e2)] = k
    return out


def check_graph(dag, roots, polys, rng):
    for _ in range(5):
        x = [Fraction(rng.randint(-50, 50), rng.randint(1, 20)) for _ in range(12)]
        for r, p in zip(roots, polys):
            assert dag.eval(r, x) == eval_poly(p, x)


def check_formulas(q0, q3, rng):
    """Exact check of the formulas against geometry. For random rational object points, poses and
    cameras (so the data are consistent), the true squared depths are roots of the quadratics:
      * z_i^2 of Q0 with the indices shifted by i, for i = 0, 1, 2;
      * z_3^2 of the paper's Q3;
      * z_3^2 / b0 of Q0 evaluated in the frame where point 0 is on the optical axis and slots
        0, 1, 2 hold points 3, 1, 2 (the formula solveScales uses for point 3). In the variables of
        the usual frame the inputs of that evaluation are
            a' = (a0, c2, c1), c' = (c0, a2, a1), b' = (b0, b1 b0 / d2^2, b2 b0 / d1^2),
            d' = (d0 b0 / (d1 d2), b0 / d1, b0 / d2).
    The last two are different quadratics with the true root in common: their other roots differ,
    so under noise the two give slightly different depths for point 3."""
    def rnd():
        return Fraction(rng.randint(-30, 30), rng.randint(1, 9))

    def dot(u, v):
        return sum(p * q for p, q in zip(u, v))

    for _ in range(3):
        P = [[rnd() for _ in range(3)] for _ in range(4)]
        x, y, z = rnd() / 10, rnd() / 10, rnd() / 10      # rational rotation (Cayley)
        n = 1 + x * x + y * y + z * z
        R = [[(1 + x * x - y * y - z * z) / n, 2 * (x * y - z) / n, 2 * (x * z + y) / n],
             [2 * (x * y + z) / n, (1 - x * x + y * y - z * z) / n, 2 * (y * z - x) / n],
             [2 * (x * z - y) / n, 2 * (y * z + x) / n, (1 - x * x - y * y + z * z) / n]]
        t = [rnd() / 10, rnd() / 10, 40 + rnd()]
        X = [[dot(R[k], p) + t[k] for k in range(3)] for p in P]
        q = [[Xi[0] / Xi[2], Xi[1] / Xi[2], Fraction(1)] for Xi in X]   # rays; the depths are Xi[2]
        G = [[dot(q[i], q[j]) for j in range(4)] for i in range(4)]
        D = [[dot([u - v for u, v in zip(P[i], P[j])], [u - v for u, v in zip(P[i], P[j])])
              for j in range(4)] for i in range(4)]
        a = [D[(i + 1) % 3][(i + 2) % 3] for i in range(3)]
        c = [D[i][3] for i in range(3)]
        b = [G[i][i] * G[3][3] / G[i][3] ** 2 for i in range(3)]
        d = [G[(i + 1) % 3][(i + 2) % 3] * G[3][3] / (G[(i + 1) % 3][3] * G[(i + 2) % 3][3]) for i in range(3)]
        v = a + c + b + d
        zz = [X[i][2] ** 2 * G[i][3] ** 2 / G[3][3] for i in range(3)] + [X[3][2] ** 2 * G[3][3]]

        def value(polys, at, root):
            return eval_poly(polys[0], at) + eval_poly(polys[1], at) * root + eval_poly(polys[2], at) * root ** 2

        for i in range(3):
            assert value([shift_indices(p, i) for p in q0], v, zz[i]) == 0
        assert value(q3, v, zz[3]) == 0
        frame_b = [a[0], c[2], c[1], c[0], a[2], a[1],
                   b[0], b[1] * b[0] / d[2] ** 2, b[2] * b[0] / d[1] ** 2,
                   d[0] * b[0] / (d[1] * d[2]), b[0] / d[1], b[0] / d[2]]
        assert value(q0, frame_b, zz[3] / b[0]) == 0


def main():
    q0 = [parse_poly(s) for s in X0]
    q3 = [parse_poly(s) for s in X3]
    rng = random.Random(1)
    check_formulas(q0, q3, rng)

    # Q0 alone; node counts with a separate table per coefficient, as in the original
    counts = []
    for p in q0:
        d = Dag("original"); d.build(p); counts.append(len(d.nodes))
    dag = Dag()
    roots = [dag.build(p) for p in q0]
    check_graph(dag, roots, q0, rng)
    print("Q0: terms", [len(p) for p in q0], "separate nodes", counts, "shared nodes", len(dag.nodes))
    emit(dag, sys.argv[1], [
        "// Coefficients X00, X01, X02 of Q0 (Lehavi-Osserman, arXiv:2501.13058,",
        "// Appendix B) as one straight-line program with shared subexpressions.",
        f"// {len(dag.nodes)} nodes in total. One graph per coefficient, built by the paper's rule with",
        f"// sorted keys, needs {counts[0]} + {counts[1]} + {counts[2]}; the paper's Remark 6.1 reports 113 + 150 + 122.",
    ], "static inline void p4pEvalQ0Coeffs(const Lanes* in, Lanes& x0, Lanes& x1, Lanes& x2)",
        [("x0", roots[0]), ("x1", roots[1]), ("x2", roots[2])])

    # all four quadratics in one graph: Q1 and Q2 are Q0 with shifted indices; Q3 as in the paper
    polys = q0 + [shift_indices(p, 1) for p in q0] + [shift_indices(p, 2) for p in q0] + q3
    dag = Dag(priority=PRIORITY_ALL)
    roots = [dag.build(p) for p in polys]
    check_graph(dag, roots, polys, rng)
    print("Q0, Q1, Q2, Q3 in one graph:", len(dag.nodes), "nodes")
    emit(dag, sys.argv[2], [
        "// Coefficients of the four quadratics Q0, Q1, Q2, Q3 (Lehavi-Osserman, arXiv:2501.13058,",
        "// Appendix B; Q1 and Q2 are Q0 with the indices shifted cyclically) as one straight-line",
        f"// program with shared subexpressions: {len(dag.nodes)} nodes, against 4 * 303 = 1212 for four",
        "// evaluations of Q0. out[i][k] is the coefficient of x^k in Q_i, whose roots are z_i^2.",
    ], "static inline void p4pEvalAllCoeffs(const Lanes* in, Lanes out[4][3])",
        [(f"out[{i // 3}][{i % 3}]", r) for i, r in enumerate(roots)])


if __name__ == "__main__":
    main()
