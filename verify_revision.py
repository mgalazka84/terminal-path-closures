"""Finite checks of the closure figure, an ordinary ladder and numerical constants."""
from collections import deque
from fractions import Fraction
import json
from pathlib import Path

def add_edge(g, a, b):
    g.setdefault(a, set()).add(b)
    g.setdefault(b, set()).add(a)

def closure(g, terminals, h):
    result = set(terminals)
    for start in terminals:
        stack = [(start, (start,))]
        while stack:
            v, path = stack.pop()
            if len(path) - 1 >= h:
                continue
            for w in g[v]:
                if w in path:
                    continue
                new = path + (w,)
                if w in terminals:
                    result.update(new)
                else:
                    stack.append((w, new))
    return result

def distances(g, start):
    dist, queue = {start: 0}, deque([start])
    while queue:
        v = queue.popleft()
        for w in g[v]:
            if w not in dist:
                dist[w] = dist[v] + 1
                queue.append(w)
    return dist

def main():
    graph = {}
    add_edge(graph, 0, 8)
    active = [(0, 8)]
    levels = {0: 0, 8: 0}
    for level in range(1, 4):
        following = []
        for a, b in active:
            w = (a + b) // 2
            levels[w] = level
            add_edge(graph, a, w)
            add_edge(graph, w, b)
            following.extend(((a, w), (w, b)))
        active = following
    initial = {0, 8}
    first = closure(graph, initial, 3)
    second = closure(graph, first, 3)
    assert first == {v for v, level in levels.items() if level <= 2}
    assert second == set(graph)
    assert (len(initial), len(first), len(second)) == (2, 5, 9)

    ladder = {}
    for rail in range(2):
        for i in range(4):
            add_edge(ladder, (rail, i), (rail, i + 1))
    for i in range(5):
        add_edge(ladder, (0, i), (1, i))
    centres = ((0, 2), (1, 2))
    d0, d1 = (distances(ladder, c) for c in centres)
    for v in ladder:
        own, other = (d0, d1) if v[0] == 0 else (d1, d0)
        assert own[v] <= 2 and own[v] < other[v]
    boundary = {v for v in ladder if any(w[0] != v[0] for w in ladder[v])}
    assert len(boundary) == 10 == 2 + 2 * 2 * (3 - 1) * (2 - 1)

    h, t, k = 6, 3, 2
    kappa = 2 ** (h - 1) * (h - 1) * Fraction(h - 1, h - 2) ** (h - 2)
    b = 1 + kappa * (t - 1)
    delta = 1 + (1 + 2 * k * (t - 1)) * b ** k
    assert b == Fraction(3129, 4)
    assert delta == Fraction(88115785, 16)
    result = {
        "closure_figure": {"vertices": len(graph), "edges": sum(map(len, graph.values())) // 2,
                           "initial": sorted(initial), "first": sorted(first), "second": sorted(second)},
        "ordinary_ladder": {"vertices": len(ladder), "boundary_vertices": len(boundary),
                          "strong_radius_each_rail": 2, "unique_voronoi_assignment": True},
        "constants": {"b_6_3": str(b), "delta_2_3": str(delta)},
        "all_checks_passed": True,
        "scope": "Finite illustrations and numerical examples; not a proof of the general theorems."
    }
    Path(__file__).with_name("revision_verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))

if __name__ == "__main__":
    main()
