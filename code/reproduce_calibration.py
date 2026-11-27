#!/usr/bin/env python3
"""Finite-data discovery-depth pilot for the toolkit T_1.

Implements the transforms as printed in Definition 3.4 of the manuscript
and the finite recurrence test in Definition 7.2.

Only the Python standard library is required.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Iterable, Sequence

NAMES = [
    "BIN", "BIN^-1", "PSUM", "PSUM^-1", "INVERT", "INVERT^-1",
    "EULER", "EULER^-1", "EXP", "LOG", "FAC", "FAC^-1", "Q", "Q^-1"
]
PRIMES = (1_000_000_007, 1_000_000_009)


def F(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def trim_pad(a: Sequence[Fraction], n: int) -> list[Fraction]:
    return [F(x) for x in a[:n]] + [Fraction(0)] * max(0, n-len(a))


def poly_mul(a: Sequence[Fraction], b: Sequence[Fraction], n: int) -> list[Fraction]:
    out = [Fraction(0) for _ in range(n)]
    for i, ai in enumerate(a[:n]):
        if not ai:
            continue
        for j, bj in enumerate(b[:n-i]):
            if bj:
                out[i+j] += ai*bj
    return out


def poly_inv(a: Sequence[Fraction], n: int) -> list[Fraction]:
    a = trim_pad(a, n)
    if not a[0]:
        raise ValueError("power-series inverse requires nonzero constant term")
    out = [Fraction(0) for _ in range(n)]
    out[0] = 1/a[0]
    for m in range(1, n):
        out[m] = -sum(a[k]*out[m-k] for k in range(1, m+1))/a[0]
    return out


def poly_exp(a: Sequence[Fraction], n: int) -> list[Fraction]:
    a = trim_pad(a, n)
    if a[0] != 0:
        raise ValueError("EXP requires a_0=0")
    out = [Fraction(0) for _ in range(n)]
    out[0] = Fraction(1)
    # If F=exp(A), then m f_m = sum_{k=1}^m k a_k f_{m-k}.
    for m in range(1, n):
        out[m] = sum(F(k)*a[k]*out[m-k] for k in range(1, m+1))/m
    return out


def poly_log(a: Sequence[Fraction], n: int) -> list[Fraction]:
    a = trim_pad(a, n)
    if a[0] != 1:
        raise ValueError("LOG requires constant term 1")
    inv = poly_inv(a, n)
    deriv = [Fraction(k)*a[k] for k in range(1, n)] + [Fraction(0)]
    q = poly_mul(deriv, inv, n)
    out = [Fraction(0) for _ in range(n)]
    for m in range(1, n):
        out[m] = q[m-1]/m
    return out


def euler_factor(exponent: Fraction, n: int, step: int) -> list[Fraction]:
    """Truncated (1-x^step)^(-exponent)."""
    out = [Fraction(0) for _ in range(n)]
    out[0] = Fraction(1)
    c = Fraction(1)
    for j in range(1, (n-1)//step + 1):
        c *= (exponent + j - 1)/j
        out[j*step] = c
    return out


def euler_forward(a: Sequence[Fraction], n: int) -> list[Fraction]:
    a = trim_pad(a, n)
    if a[0] != 0:
        raise ValueError("EULER requires a_0=0")
    p = [Fraction(0) for _ in range(n)]
    p[0] = Fraction(1)
    for m in range(1, n):
        if a[m]:
            p = poly_mul(p, euler_factor(a[m], n, m), n)
    return p


def euler_inverse(b: Sequence[Fraction], n: int) -> list[Fraction]:
    b = trim_pad(b, n)
    if b[0] != 1:
        raise ValueError("EULER inverse requires b_0=1")
    a = [Fraction(0) for _ in range(n)]
    p = [Fraction(0) for _ in range(n)]
    p[0] = Fraction(1)
    for m in range(1, n):
        # The coefficient of x^m after adding factor m is p[m] + a_m.
        a[m] = b[m] - p[m]
        if a[m]:
            p = poly_mul(p, euler_factor(a[m], n, m), n)
    return a


def transform(seq: Sequence[Fraction], op: str) -> tuple[Fraction, ...]:
    n = len(seq)
    a = trim_pad(seq, n)
    if op == "BIN":
        return tuple(sum(F(math.comb(m, k))*a[k] for k in range(m+1)) for m in range(n))
    if op == "BIN^-1":
        return tuple(sum(F((-1)**(m-k)*math.comb(m, k))*a[k] for k in range(m+1)) for m in range(n))
    if op == "PSUM":
        out, s = [], Fraction(0)
        for x in a:
            s += x
            out.append(s)
        return tuple(out)
    if op == "PSUM^-1":
        return tuple([a[0]] + [a[m]-a[m-1] for m in range(1, n)])
    if op == "INVERT":
        if a[0] != 0:
            raise ValueError("INVERT requires a_0=0")
        den = [Fraction(1)-a[0]] + [-x for x in a[1:]]
        return tuple(poly_mul(a, poly_inv(den, n), n))
    if op == "INVERT^-1":
        if a[0] != 0:
            raise ValueError("INVERT inverse requires b_0=0")
        den = [Fraction(1)+a[0]] + a[1:]
        return tuple(poly_mul(a, poly_inv(den, n), n))
    if op == "EULER":
        return tuple(euler_forward(a, n))
    if op == "EULER^-1":
        return tuple(euler_inverse(a, n))
    if op == "EXP":
        # EGF coefficients: exp(sum a_n x^n/n!).
        if a[0] != 0:
            raise ValueError("EXP requires a_0=0")
        scaled = [a[k]/math.factorial(k) for k in range(n)]
        g = poly_exp(scaled, n)
        return tuple(g[k]*math.factorial(k) for k in range(n))
    if op == "LOG":
        # Inverse of EXP; input EGF has constant term 1.
        if a[0] != 1:
            raise ValueError("LOG requires b_0=1")
        scaled = [a[k]/math.factorial(k) for k in range(n)]
        h = poly_log(scaled, n)
        return tuple(h[k]*math.factorial(k) for k in range(n))
    if op == "FAC":
        return tuple(a[k]*math.factorial(k) for k in range(n))
    if op == "FAC^-1":
        return tuple(a[k]/math.factorial(k) for k in range(n))
    if op == "Q":
        return tuple(a[k]*(2**(k*(k-1)//2)) for k in range(n))
    if op == "Q^-1":
        return tuple(a[k]/(2**(k*(k-1)//2)) for k in range(n))
    raise KeyError(op)


def matrix_mod_rank(a: Sequence[Fraction], n: int, r: int, d: int, p: int) -> int:
    cols = (r+1)*(d+1)
    rows = n-r
    mat = [[0]*cols for _ in range(rows)]
    # map (i,j) -> i*(d+1)+j
    for row, idx in enumerate(range(rows)):
        powers = [1]
        for _ in range(d):
            powers.append((powers[-1]*idx) % p)
        col = 0
        for i in range(r+1):
            if isinstance(a[idx+i], int):
                val = a[idx+i] % p
            else:
                den = a[idx+i].denominator % p
                if den == 0:
                    return -1
                val = (a[idx+i].numerator % p)*pow(den, p-2, p) % p
            for j in range(d+1):
                mat[row][col] = val*powers[j] % p
                col += 1
    rank = 0
    for col in range(cols):
        pivot = next((rr for rr in range(rank, rows) if mat[rr][col]), None)
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col], p-2, p)
        prow = mat[rank]
        for j in range(col, cols):
            prow[j] = prow[j]*inv % p
        for rr in range(rank+1, rows):
            fac = mat[rr][col]
            if fac:
                rowv = mat[rr]
                for j in range(col, cols):
                    rowv[j] = (rowv[j]-fac*prow[j]) % p
        rank += 1
        if rank == rows:
            break
    return rank


def exact_has_nonzero_kernel(a: Sequence[Fraction], n: int, r: int, d: int) -> bool:
    cols = (r+1)*(d+1)
    rows = n-r
    mat = []
    for idx in range(rows):
        row = []
        powers = [1]
        for _ in range(d):
            powers.append(powers[-1]*idx)
        for i in range(r+1):
            for j in range(d+1):
                row.append(F(a[idx+i])*powers[j])
        mat.append(row)
    rank = 0
    for col in range(cols):
        pivot = next((rr for rr in range(rank, rows) if mat[rr][col]), None)
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        pv = mat[rank][col]
        # Normalize pivot row.
        for j in range(col, cols):
            mat[rank][j] /= pv
        # Eliminate below.
        prow = mat[rank]
        for rr in range(rank+1, rows):
            fac = mat[rr][col]
            if fac:
                rowv = mat[rr]
                for j in range(col, cols):
                    rowv[j] -= fac*prow[j]
        rank += 1
        if rank == rows:
            break
    return rank < cols


def exact_kernel_vector(a: Sequence[Fraction], n: int, r: int, d: int):
    """Return one exact nonzero vector in the recurrence matrix kernel, or None."""
    cols = (r+1)*(d+1)
    rows = n-r
    mat = []
    for idx in range(rows):
        row = []
        powers = [1]
        for _ in range(d):
            powers.append(powers[-1]*idx)
        for i in range(r+1):
            for j in range(d+1):
                row.append(F(a[idx+i])*powers[j])
        mat.append(row)
    pivot_cols = []
    pivot_row = 0
    for col in range(cols):
        pivot = next((rr for rr in range(pivot_row, rows) if mat[rr][col]), None)
        if pivot is None:
            continue
        mat[pivot_row], mat[pivot] = mat[pivot], mat[pivot_row]
        pv = mat[pivot_row][col]
        for j in range(col, cols):
            mat[pivot_row][j] /= pv
        prow = mat[pivot_row]
        for rr in range(rows):
            if rr == pivot_row:
                continue
            fac = mat[rr][col]
            if fac:
                rowv = mat[rr]
                for j in range(col, cols):
                    rowv[j] -= fac*prow[j]
        pivot_cols.append(col)
        pivot_row += 1
        if pivot_row == rows:
            break
    free_cols = [c for c in range(cols) if c not in pivot_cols]
    if not free_cols:
        return None
    free = free_cols[0]
    vec = [Fraction(0) for _ in range(cols)]
    vec[free] = Fraction(1)
    for rr in range(len(pivot_cols)-1, -1, -1):
        pc = pivot_cols[rr]
        vec[pc] = -sum(mat[rr][j]*vec[j] for j in range(cols) if j != pc)
    return vec


def format_recurrence_witness(vec, r: int, d: int):
    polys = []
    actual_order = 0
    actual_degree = 0
    for i in range(r+1):
        coeffs = vec[i*(d+1):(i+1)*(d+1)]
        while coeffs and coeffs[-1] == 0:
            coeffs.pop()
        if coeffs:
            actual_order = i
            actual_degree = max(actual_degree, len(coeffs)-1)
        polys.append([f"{c.numerator}/{c.denominator}" for c in coeffs])
    return {"effective_order":actual_order,"effective_degree":actual_degree,"p_i_coefficients_low_to_high":polys}

def find_recurrence_witness(seq: Sequence[Fraction], max_order: int=4, max_degree: int=4, margin: int=5):
    """Find a nonzero recurrence using all equations available for its actual order.

    For each candidate order r and degree d, use N-r equations and
    (r+1)(d+1) unknown coefficients. This avoids dropping terminal
    equations for recurrences whose actual order is smaller than max_order.
    """
    n = len(seq)
    for r in range(max_order + 1):
        rows = n-r
        for d in range(max_degree + 1):
            cols = (r+1)*(d+1)
            if rows < cols + margin:
                continue
            # A full-rank reduction modulo a prime proves full rank over Q.
            modular_full_rank = False
            for p in PRIMES:
                rank = matrix_mod_rank(seq, n, r, d, p)
                if rank == cols:
                    modular_full_rank = True
                    break
            if modular_full_rank:
                continue
            if exact_has_nonzero_kernel(seq, n, r, d):
                vec = exact_kernel_vector(seq, n, r, d)
                if vec is not None:
                    return {
                        "order_bound": r,
                        "degree_bound": d,
                        "recurrence_witness": format_recurrence_witness(vec, r, d),
                    }
    return None


def recurrence_test(seq: Sequence[Fraction], max_order: int=4, max_degree: int=4, margin: int=5):
    return find_recurrence_witness(seq, max_order, max_degree, margin) is not None


def discover_depth(seq: Sequence[int | Fraction], max_order=4, max_degree=4, budget=3, margin=5):
    start = tuple(F(x) for x in seq)
    found = find_recurrence_witness(start, max_order, max_degree, margin)
    if found is not None:
        return {"depth": 0, "chain": [], "status": "found", **found}
    seen = {start}
    frontier = [(start, [])]
    for depth in range(1, budget+1):
        nxt = []
        for state, chain in frontier:
            for op in NAMES:
                try:
                    out = transform(state, op)
                except (ValueError, ZeroDivisionError, OverflowError):
                    continue
                if out in seen:
                    continue
                seen.add(out)
                new_chain = chain+[op]
                found = find_recurrence_witness(out, max_order, max_degree, margin)
                if found is not None:
                    return {"depth": depth, "chain": new_chain, "status": "found", **found}
                nxt.append((out, new_chain))
        frontier = nxt
    return {"depth": None, "chain": [], "status": f"not_found_within_budget_{budget}",
            "order_bound": max_order, "degree_bound": max_degree, "recurrence_witness": None}


def bell_numbers(n: int) -> list[int]:
    b = [0]*n
    if n == 0: return b
    b[0] = 1
    for m in range(0, n-1):
        b[m+1] = sum(math.comb(m, k)*b[k] for k in range(m+1))
    return b


def partition_numbers(n: int) -> list[int]:
    p = [0]*n
    if n == 0: return p
    p[0] = 1
    for m in range(1, n):
        total = 0
        k = 1
        while True:
            g1 = k*(3*k-1)//2
            if g1 > m: break
            sign = 1 if k % 2 else -1
            total += sign*p[m-g1]
            g2 = k*(3*k+1)//2
            if g2 <= m: total += sign*p[m-g2]
            k += 1
        p[m] = total
    return p


def derangements(n: int) -> list[int]:
    d = [0]*n
    if n == 0: return d
    d[0] = 1
    if n > 1: d[1] = 0
    for m in range(2, n): d[m] = (m-1)*(d[m-1]+d[m-2])
    return d


def connected_graphs(n: int) -> list[int]:
    # EGF convention: c_0=0; for n>=1 these values agree with OEIS A001187(n).
    # OEIS A001187 itself lists a(0)=1 when the empty graph is counted.
    c = [0]*n
    if n == 0: return c
    c[1] = 1
    for m in range(2, n):
        all_graphs = 2**(m*(m-1)//2)
        c[m] = all_graphs - sum(math.comb(m-1,k-1)*c[k]*2**((m-k)*(m-k-1)//2) for k in range(1,m))
    return c


def calibration_data(n: int=35):
    z = [0]+[1]*(n-1)
    return {
        "unit_step_0_1_1": z,
        "derangements_A000166": derangements(n),
        "partitions_A000041": partition_numbers(n),
        "Bell_A000110": bell_numbers(n),
        "connected_labelled_graphs_c0_0_A001187": connected_graphs(n),
        "2_binom_n_2": [2**(k*(k-1)//2) for k in range(n)],
        "2_2binom_n_2": [2**(2*k*(k-1)//2) for k in range(n)],
        "2_3binom_n_2": [2**(3*k*(k-1)//2) for k in range(n)],
    }


def run_self_test(outdir: Path, n: int=35, budget: int=3):
    outdir.mkdir(parents=True, exist_ok=True)
    # Check every transform/inverse pair on exact rational prefixes.
    sample = [Fraction(0), Fraction(2), Fraction(-1), Fraction(3,2), Fraction(1), Fraction(-2), Fraction(4), Fraction(0), Fraction(1), Fraction(3)]
    pair_specs = [
        ("BIN", "BIN^-1", sample),
        ("PSUM", "PSUM^-1", sample),
        ("INVERT", "INVERT^-1", [Fraction(0)] + sample[1:]),
        ("EULER", "EULER^-1", [Fraction(0)] + sample[1:]),
        ("EXP", "LOG", [Fraction(0)] + sample[1:]),
        ("FAC", "FAC^-1", sample),
        ("Q", "Q^-1", sample),
    ]
    pair_checks = {}
    for forward, inverse, vec in pair_specs:
        restored = transform(transform(vec, forward), inverse)
        pair_checks[f"{forward}/{inverse}"] = (tuple(vec) == restored)
    u = [0] + [1]*(n-1)
    pair_checks["EULER(unit_step)=partitions"] = (list(transform(u, "EULER")) == partition_numbers(n))
    pair_checks["EXP(unit_step)=Bell"] = (list(transform(u, "EXP")) == bell_numbers(n))
    pair_checks["EXP(connected_graphs)=all_graphs"] = (list(transform(connected_graphs(n), "EXP")) == [2**(k*(k-1)//2) for k in range(n)])
    if not all(pair_checks.values()):
        raise AssertionError(f"Transform validation failed: {pair_checks}")
    (outdir/"transform_validation.json").write_text(json.dumps(pair_checks, indent=2), encoding="utf-8")
    rows = []
    for name, seq in calibration_data(n).items():
        print(f"Testing {name} ...", flush=True)
        t0 = time.time()
        res = discover_depth(seq, budget=budget)
        rows.append({"sequence": name, "N": n, **res, "elapsed_seconds": round(time.time()-t0, 3)})
        print(f"  {res['status']}; depth={res['depth']}; chain={res['chain']}; time={rows[-1]['elapsed_seconds']}s", flush=True)
    with (outdir/"calibration_results.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    with (outdir/"calibration_results.json").open("w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=2)
    with (outdir/"calibration_sequences.json").open("w", encoding="utf-8") as f:
        json.dump(calibration_data(n), f)
    import hashlib, platform
    script_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (outdir/"run_metadata.json").write_text(json.dumps({
        "run_type":"calibration_self_test", "python_version":platform.python_version(),
        "N":n, "max_order":4, "max_degree":4, "margin":5, "budget":budget,
        "transform_count":len(NAMES), "script_sha256":script_hash,
        "date_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())
    }, indent=2), encoding="utf-8")
    return rows


def parse_int_data(data: str) -> list[int] | None:
    parts = [x.strip() for x in data.split(",")]
    if len(parts) == 0 or any(not re.fullmatch(r"[+-]?\d+", x) for x in parts):
        return None
    return [int(x) for x in parts]


def oeis_get(query: str, start: int=0):
    params = urllib.parse.urlencode({"fmt":"json", "q":query, "start":start})
    url = "https://oeis.org/search?"+params
    req = urllib.request.Request(url, headers={"User-Agent":"DiscoveryDepthResearch/0.1 (academic reproducibility; contact via manuscript authors)"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    if isinstance(payload, list):
        return payload
    if isinstance(payload, dict):
        return payload.get("results", [])
    return []


def collect_oeis(limit: int, terms_needed: int, outdir: Path, seed: int=20261126):
    """Collect a reproducible pilot sample from OEIS core/nice searches.

    We retrieve a candidate pool from each keyword search, then take a
    deterministic 50/50 stratified sample (for even limits). Search results
    are cached in the output so the sample can be audited.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    candidates_by_keyword = {"core": {}, "nice": {}}
    fetch_log = []
    pool_target = max(100, 3 * ((limit + 1)//2))
    for keyword in ("core", "nice"):
        kept = 0
        start = 0
        while kept < pool_target and start < 5000:
            try:
                page = oeis_get(f"keyword:{keyword}", start)
            except Exception as exc:
                fetch_log.append({"keyword":keyword,"start":start,"error":str(exc)})
                raise RuntimeError(f"OEIS request failed for keyword:{keyword} start={start}: {exc}")
            if not page:
                break
            for rec in page:
                num = rec.get("number")
                if num is None:
                    continue
                seq_id = f"A{int(num):06d}"
                data = parse_int_data(rec.get("data", ""))
                kws = [x.strip() for x in str(rec.get("keyword", "")).split(",") if x.strip()]
                if data is None or len(data) < terms_needed:
                    continue
                entry = {
                    "id":seq_id,
                    "number":int(num),
                    "name":rec.get("name", ""),
                    "offset":rec.get("offset", ""),
                    "keywords":kws,
                    "terms":data[:terms_needed],
                    "source_keyword_query":keyword,
                    "indexing_note":"terms are reindexed by their position in the retrieved OEIS data; original OEIS offset is retained above",
                }
                candidates_by_keyword[keyword][seq_id] = entry
            kept = len(candidates_by_keyword[keyword])
            start += max(10, len(page))
            time.sleep(0.35)
        fetch_log.append({"keyword":keyword,"qualified_candidates":kept,"last_start":start})

    core_pool = [x for x in candidates_by_keyword["core"].values() if "core" in x["keywords"]]
    nice_pool = [x for x in candidates_by_keyword["nice"].values() if "nice" in x["keywords"] and "core" not in x["keywords"]]
    rng = random.Random(seed)
    rng.shuffle(core_pool)
    rng.shuffle(nice_pool)
    n_core = limit // 2
    n_nice = limit - n_core
    if len(core_pool) < n_core:
        raise RuntimeError(f"Only {len(core_pool)} qualifying core entries were collected; {n_core} are required. Increase collection pagination or lower the limit.")
    chosen = core_pool[:n_core] + nice_pool[:n_nice]
    if len(chosen) < limit:
        # Top up from remaining unique candidates, preserving determinism.
        selected_ids = {x["id"] for x in chosen}
        all_pool = {**candidates_by_keyword["core"], **candidates_by_keyword["nice"]}
        extra = [x for sid,x in all_pool.items() if sid not in selected_ids and len(x["terms"]) >= terms_needed]
        rng.shuffle(extra)
        chosen.extend(extra[:limit-len(chosen)])
    if len(chosen) < limit:
        raise RuntimeError(f"Only {len(chosen)} unique qualifying entries were collected; {limit} are required.")
    chosen = chosen[:limit]
    for it in chosen:
        it["primary_group"] = "core" if "core" in it["keywords"] else "nice"
    rng.shuffle(chosen)
    with (outdir/"oeis_sample.json").open("w", encoding="utf-8") as f:
        json.dump(chosen, f, ensure_ascii=False, indent=2)
    with (outdir/"oeis_sample.csv").open("w", newline="", encoding="utf-8") as f:
        fields = ["id","name","offset","keywords","primary_group","terms"]
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
        for it in chosen:
            w.writerow({"id":it["id"],"name":it["name"],"offset":it["offset"],"keywords":";".join(it["keywords"]),"primary_group":it["primary_group"],"terms":",".join(map(str,it["terms"]))})
    group_counts = {"core":sum(1 for x in chosen if x["primary_group"]=="core"), "nice":sum(1 for x in chosen if x["primary_group"]=="nice")}
    with (outdir/"collection_log.json").open("w", encoding="utf-8") as f:
        json.dump({"date_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),"seed":seed,"terms_needed":terms_needed,"requested_limit":limit,"actual_count":len(chosen),"primary_group_counts":group_counts,"sample_design":"pilot sample: target half core and half nice-only, with deterministic random selection from the first qualifying OEIS search pool returned by each keyword query; this is not a probability sample from the entire OEIS","oeis_queries":["keyword:core","keyword:nice"],"log":fetch_log,"reindexing":"terms are indexed internally from 0 in their displayed order; original OEIS offset is retained per entry","attribution":"Data from The On-Line Encyclopedia of Integer Sequences (OEIS), https://oeis.org, used under CC BY-SA 4.0."}, f, ensure_ascii=False, indent=2)
    return chosen


def run_oeis_analysis(data_file: Path, outdir: Path, budget: int=3, n: int=35):
    items = json.loads(data_file.read_text(encoding="utf-8"))
    rows = []
    for i, item in enumerate(items, 1):
        seq = item["terms"][:n]
        if len(seq) < n:
            continue
        print(f"[{i}/{len(items)}] {item['id']} {item.get('name','')[:45]}", flush=True)
        t0 = time.time()
        res = discover_depth(seq, budget=budget)
        rows.append({"id":item["id"],"name":item.get("name",""),"primary_group":item.get("primary_group",""),"N":n,**res,"elapsed_seconds":round(time.time()-t0,3)})
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir/"oeis_depth_results.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else ["id"])
        w.writeheader(); w.writerows(rows)
    counts = {}
    for row in rows:
        key = str(row["depth"]) if row["depth"] is not None else f">{budget}"
        counts[key] = counts.get(key,0)+1
    summary = {"N":n,"budget":budget,"number_of_sequences_analyzed":len(rows),"depth_counts":counts,"status_note":"not_found_within_budget is not a proof of infinite theoretical depth"}
    (outdir/"oeis_depth_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    return rows, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["self-test","collect","analyze"], default="self-test")
    parser.add_argument("--out", default="discovery_depth_output")
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--N", type=int, default=35)
    parser.add_argument("--budget", type=int, default=3)
    parser.add_argument("--data", default="discovery_depth_output/oeis_sample.json")
    args = parser.parse_args()
    out = Path(args.out)
    if args.mode == "self-test":
        run_self_test(out, args.N, args.budget)
    elif args.mode == "collect":
        items = collect_oeis(args.limit, args.N, out)
        print(f"Collected {len(items)} OEIS entries. Files saved in {out}.")
    elif args.mode == "analyze":
        rows, summary = run_oeis_analysis(Path(args.data), out, args.budget, args.N)
        print(json.dumps(summary,indent=2))

if __name__ == "__main__":
    main()
