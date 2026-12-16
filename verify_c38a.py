#!/usr/bin/env python3
"""
AST-zero-float exact-integer verifier for C_38a > 2^64/7005160740000000000 > 2.63330775.

Applies exact 96-bit directed-power length transport from the pinned Sonny [Son2026-38a]
base tables (q0 = 7005181359400581633) and NIGHTFALL [NW2026-38a] fresh tables
(w <= 15, d <= 10 at q1 = 7005161407738956280) down to q_new = 7005160740000000000
using the exact degree caps of [NW2026-38a], then verifies all 4,096 componentwise
subsolution and contraction inequalities and finite-stage (k = 400) normalized
renewal mass > 1 in exact Fraction arithmetic.

Pure Python stdlib (int + Fraction only). Zero floats, zero math/decimal imports.
"""

import copy
import gzip
import hashlib
import json
import os
import sys
from fractions import Fraction as Q

S = 1 << 56
G = 64
N = G * G
POW_UNIT = 1 << 96


def rat(pair):
    return Q(int(pair[0]), int(pair[1]))


def strip_cap(w, g):
    return 80 * w * w + (241 + g) * w + 8


def kernel_cap(d):
    return 120 * d * d + (496 + 8 * G) * d + 12


def pow_down(q_num, q_den, exp):
    """Exact floor((q_num / q_den)^exp * 2^96) / 2^96 via outward-downward squaring."""
    x = (q_num * POW_UNIT) // q_den
    y = POW_UNIT
    while exp:
        if exp & 1:
            y = (y * x) // POW_UNIT
        x = (x * x) // POW_UNIT
        exp >>= 1
    return y


def verify_cert(cert, base, fresh, base_sha, fresh_sha):
    if base_sha != cert["base_sha256"]:
        raise ValueError("base.json.gz SHA-256 mismatch")
    if fresh_sha != cert["fresh_sha256"]:
        raise ValueError("fresh.json.gz SHA-256 mismatch")

    q0 = int(base["q"])
    q1 = int(fresh["q"])
    q2 = int(cert["q_new"])
    W = int(fresh["w"])
    E = int(fresh["e"])
    if not (0 < q2 < q1 < q0):
        raise ValueError(f"Require 0 < q_new < q1 < q0, got ({q2}, {q1}, {q0})")

    lb = rat(cert["claimed_lb"])
    # Certify 2^64 / q2 > lb <=> 2^64 * lb.den > q2 * lb.num
    if not ((1 << 64) * lb.denominator > q2 * lb.numerator):
        raise ValueError(f"2^64 / {q2} not strictly > {lb}")

    f = int(cert["f"])
    r_num = int(cert["r_num"])
    r_den = int(cert["r_den"])
    k_stage = int(cert["k_stage"])
    if f <= 0 or not (0 < r_num < r_den) or k_stage <= 0:
        raise ValueError("Invalid renewal parameters")

    cache0 = {}
    cache1 = {}

    def sc0(m, n):
        if n not in cache0:
            cache0[n] = pow_down(q2, q0, n)
        return (m * cache0[n]) // POW_UNIT

    def sc1(m, n):
        if n not in cache1:
            cache1[n] = pow_down(q2, q1, n)
        return (m * cache1[n]) // POW_UNIT

    I = {}
    for w_s, a in base["I_lo"].items():
        w = int(w_s)
        if w <= W:
            I[w] = sc1(int(fresh["I"][w_s]), strip_cap(w, 0))
        else:
            I[w] = sc0(int(a), strip_cap(w, 0))

    F = {}
    for w_s, row in base["F_lo"].items():
        w = int(w_s)
        if w <= W:
            frow = fresh["F"][w_s]
            F[w] = [sc1(int(a), strip_cap(w, 2 + t // G + t % G)) for t, a in enumerate(frow)]
        else:
            F[w] = [sc0(int(a), strip_cap(w, 2 + t // G + t % G)) for t, a in enumerate(row)]

    V = {}
    for w_s, row in base["V_lo"].items():
        w = int(w_s)
        V[w] = [sc0(int(a), strip_cap(w, 2 + t // G + t % G)) for t, a in enumerate(row)]

    K = {}
    for d_s, row in base["KU_lo"].items():
        d = int(d_s)
        if d <= E:
            krow = fresh["K"][d_s]
            K[d] = [sc1(int(a), kernel_cap(d)) for a in krow]
        else:
            K[d] = [sc0(int(a), kernel_cap(d)) for a in row]

    U = base["U"]
    if len(U) != N:
        raise ValueError("Expected 4096 states in U")

    v = [sum(row[i] for row in V.values()) for i in range(N)]
    ku = [sum(row[i] for row in K.values()) for i in range(N)]

    min_slack = None
    for i in range(N):
        slack = S * v[i] + f * ku[i] - f * U[i]
        if slack < 0:
            raise ValueError(f"Subsolution failed at state {i}: slack={slack}")
        if min_slack is None or slack < min_slack:
            min_slack = slack
        if (r_den - r_num) * f * U[i] > r_den * S * v[i]:
            raise ValueError(f"Contraction failed at state {i}")

    def pair(u_v, v_v):
        acc = 0
        for a in range(G):
            ag = a * G
            for b in range(G):
                acc += u_v[ag + b] * v_v[b * G + a]
        return Q(2 * acc, S * S)

    def suf(c):
        return [sum(F[j][t] for j in range(c, 19)) for t in range(N)]

    m_mass = Q(sum(I.values()), S) + sum(pair(V[i], suf(20 - i)) for i in V)
    z_mass = sum(pair(K[d], suf(19 - d)) for d in K)
    r = Q(r_num, r_den)
    total_mass = m_mass + (1 - (r ** k_stage)) * Q(f, S) * z_mass
    if not (total_mass > 1):
        raise ValueError(f"Normalized renewal mass {total_mass} <= 1")

    return {
        "q2": q2,
        "lb": lb,
        "min_slack": min_slack,
        "mass": total_mass,
    }


def run_negative_controls(cert, base, fresh, base_sha, fresh_sha):
    controls = []

    # NC1: Stage k=1 MUST fail (renewal mass <= 1)
    c1 = copy.deepcopy(cert)
    c1["k_stage"] = 1
    controls.append(("NC1_stage1_insufficient", c1))

    # NC2: Push q_new too small (below limit -> mass <= 1)
    c2 = copy.deepcopy(cert)
    c2["q_new"] = cert["q_new"] - 10 ** 12
    controls.append(("NC2_q_too_small", c2))

    # NC3: Inflate claimed_lb above 2^64 / q_new
    c3 = copy.deepcopy(cert)
    c3["claimed_lb"] = [26333078, 10000000]
    controls.append(("NC3_lb_exceeds_inv_q", c3))

    # NC4: Inflate f so subsolution inequality fails
    c4 = copy.deepcopy(cert)
    c4["f"] = cert["f"] + 10 ** 16
    controls.append(("NC4_subsolution_fail", c4))

    # NC5: Tighten contraction r_num too aggressively
    c5 = copy.deepcopy(cert)
    c5["r_num"] = 500
    controls.append(("NC5_contraction_fail", c5))

    # NC6: Tampered base SHA-256
    c6 = copy.deepcopy(cert)
    c6["base_sha256"] = "0" * 64
    controls.append(("NC6_bad_base_sha", c6))

    rejected = 0
    for name, bad in controls:
        try:
            verify_cert(bad, base, fresh, base_sha, fresh_sha)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError(f"Negative control {name} was NOT rejected!")
    return rejected, len(controls)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "c38a_cert.json")
    with open(cert_path, "rb") as f:
        cert_raw = f.read()
    cert_sha = hashlib.sha256(cert_raw).hexdigest()
    cert = json.loads(cert_raw.decode("ascii"))

    with open(os.path.join(here, cert["base_file"]), "rb") as f:
        base_gz = f.read()
    base_sha = hashlib.sha256(base_gz).hexdigest()
    base = json.loads(gzip.decompress(base_gz).decode("ascii"))

    with open(os.path.join(here, cert["fresh_file"]), "rb") as f:
        fresh_gz = f.read()
    fresh_sha = hashlib.sha256(fresh_gz).hexdigest()
    fresh = json.loads(gzip.decompress(fresh_gz).decode("ascii"))

    res = verify_cert(cert, base, fresh, base_sha, fresh_sha)
    rej, tot = run_negative_controls(cert, base, fresh, base_sha, fresh_sha)

    D15 = 10 ** 15
    m_int = (res["mass"].numerator * D15) // res["mass"].denominator
    mu_exact = Q(1 << 64, res["q2"])
    D10 = 10 ** 10
    mu_int = (mu_exact.numerator * D10) // mu_exact.denominator

    print("C_38a SAW RENEWAL CERT VERIFIED (AST-zero-float exact int/Fraction)")
    print(f"  cert SHA-256 : {cert_sha}")
    print(f"  q_new        : {res['q2']}")
    print(f"  min slack    : {res['min_slack']} >= 0 (all 4096/4096 states)")
    print(f"  norm mass    : >= {m_int // D15}.{m_int % D15:015d} > 1 (stage k=400)")
    print(f"  certified LB : 2^64/q_new = {mu_int // D10}.{mu_int % D10:010d}... > {res['lb']} = 2.63330775")
    print(f"  neg controls : {rej}/{tot} REJECTED")


if __name__ == "__main__":
    main()
