"""The edge-bound cost (orders.make_model_edges, dsl.hampath.add_edges)."""

import itertools
import math
import random

import pytest

from kobayashi_pw import from_edges, native
from kobayashi_pw.dsl.hampath import hampath_costs
from kobayashi_pw.orders import (OrderDAG, WORK_FEATURES, edge_state_bound, evaluate, make_model_edges,
                                 masks, optimize, tau_features)

C_OK = native.compiler() is not None
# the hampath problem declares the parameters of all its costs; edges uses none of them
PARAMS = {"base": [1.55], "alpha": [0.25], "beta": [0.0] * len(WORK_FEATURES)}
MODES = ["eager", "c"] if C_OK else ["eager"]


def sq(n):
    E = [(u, v) for u in range(1, n + 1) for v in range(u + 1, n + 1) if math.isqrt(u + v) ** 2 == u + v]
    return from_edges(E, range(1, n + 1))


def random_graph(rng, n, p):
    E = [(i, j) for i, j in itertools.combinations(range(n), 2) if rng.random() < p]
    return from_edges(E, range(n))


def brute_bound(c1, c2):
    """Enumerate boundary data directly: degree <= 1 or <= 2 per vertex, degree-1 vertices
    paired (canonically) or dangling, at most two dangling."""
    caps = [1] * c1 + [2] * c2
    total = 0
    for degs in itertools.product(*[range(c + 1) for c in caps]):
        ends = [i for i, d in enumerate(degs) if d == 1]

        def count(rest, dangling):
            if not rest:
                return 1
            first, others = rest[0], rest[1:]
            k = count(others, dangling + 1) if dangling < 2 else 0          # first dangles
            for j in range(len(others)):                                    # first is paired
                k += count(others[:j] + others[j + 1:], dangling)
            return k
        total += count(ends, 0)
    return total


@pytest.mark.parametrize("c1,c2", [(a, b) for a in range(5) for b in range(5)])
def test_bound_formula(c1, c2):
    assert edge_state_bound(c1, c2) == brute_bound(c1, c2)


def test_masks():
    for nb in range(8):
        n = sum(1 for k in range(nb + 1) if k <= 2 for _ in itertools.combinations(range(nb), k))
        assert masks(nb) == n


@pytest.fixture(scope="module")
def P():
    return hampath_costs()


@pytest.mark.parametrize("n", [16, 20, 25, 30])
@pytest.mark.parametrize("mode", MODES)
def test_dsl_equals_python(P, n, mode):
    g = sq(n)
    dag = OrderDAG.build(g)
    r = optimize(dag, make_model_edges(g))
    s = P.solve(g, mode=mode, output="pareto", secondary="edges", params=PARAMS)
    assert s.width == dag.pw
    assert s.secondary_cost == pytest.approx(r.cost, rel=1e-12)
    # the DSL's ordering has the same cost under the Python model (ties may differ)
    assert evaluate(g, list(s.order), make_model_edges(g), dag.pw) == pytest.approx(r.cost, rel=1e-12)


@pytest.mark.parametrize("seed", range(6))
def test_dsl_equals_python_random(P, seed):
    rng = random.Random(seed)
    g = random_graph(rng, rng.randint(8, 13), rng.uniform(0.2, 0.45))
    dag = OrderDAG.build(g)
    r = optimize(dag, make_model_edges(g))
    s = P.solve(g, mode="eager", output="pareto", secondary="edges", params=PARAMS)
    assert s.secondary_cost == pytest.approx(r.cost, rel=1e-12)


def test_prefix_field():
    g = sq(20)
    tau = list(range(1, 21))
    acc = 0
    for f in tau_features(g, tau):
        assert f.prefix == acc
        acc |= 1 << f.v
