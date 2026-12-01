"""optcount (src/C/optcount.c): exact number of minimum-width orderings,
against brute force over all permutations and the Python layer DP."""

import itertools
import math
import random
import subprocess

import pytest

from kobayashi_pw.native import try_program

OPTCOUNT = try_program("optcount")
pytestmark = pytest.mark.skipif(OPTCOUNT is None, reason="optcount unavailable (no C compiler)")


def width(order, adj):
    """max over prefixes S of |N(S) minus S|"""
    S, w = set(), 0
    for v in order:
        S.add(v)
        w = max(w, len({u for s in S for u in adj[s]} - S))
    return w


def brute(n, edges):
    adj = {v: set() for v in range(n)}
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    ws = [width(p, adj) for p in itertools.permutations(range(n))]
    k = min(ws)
    return k, ws.count(k)


def square_edges(n):
    return [(i - 1, j - 1) for i in range(1, n + 1) for j in range(i + 1, n + 1)
            if math.isqrt(i + j) ** 2 == i + j]


def run(args, stdin=None):
    out = subprocess.run([OPTCOUNT, *args], input=stdin, capture_output=True, text=True, check=True)
    return out.stdout.split()


def test_square_sum_brute():
    got = run(["-l", "-s", "1-8"])
    rows = [got[i:i + 4] for i in range(0, len(got), 4)]
    for n, (m, k, a, _) in zip(range(1, 9), rows):
        assert int(m) == n
        assert (int(k), int(a)) == brute(n, square_edges(n))


@pytest.mark.parametrize("seed", range(12))
def test_random_graph_brute(seed):
    rng = random.Random(seed)
    n = rng.randint(1, 8)
    E = [(i, j) for i, j in itertools.combinations(range(n), 2) if rng.random() < rng.choice([0.2, 0.4, 0.7])]
    text = "".join(f"{v}\n" for v in range(n)) + "".join(f"{u} {v}\n" for u, v in E)
    _, k, a, _ = run(["-l", "-"], stdin=text)
    assert (int(k), int(a)) == brute(n, E)


def test_against_python_layer_dp():
    from kobayashi_pw import from_edges, pathwidth
    from kobayashi_pw.census import full_dag
    for n in (26, 30, 33):
        g = from_edges([(i + 1, j + 1) for i, j in square_edges(n)], range(1, n + 1))
        k = pathwidth(g, want_order=False).width
        assert run(["-l", "-s", str(n)])[1:3] == [str(k), str(full_dag(g, k)[2])]


def test_fixed_k_and_start():
    # G_19 has pw 3: width <= 2 is impossible, width <= 4 counts more orderings
    assert run(["-k", "2", "-s", "19"]) == ["19", "0"]
    a3 = int(run(["-s", "19"])[1])
    assert int(run(["-k", "3", "-s", "19"])[1]) == a3
    assert int(run(["-k", "4", "-s", "19"])[1]) > a3
    assert run(["-p", "3", "-s", "19"])[1] == str(a3)
    bad = subprocess.run([OPTCOUNT, "-p", "4", "-s", "19"], capture_output=True, text=True)
    assert bad.returncode != 0 and "pw < 4" in bad.stderr
