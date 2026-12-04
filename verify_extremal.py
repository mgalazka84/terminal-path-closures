"""Finite checks for the two extremal constructions. Uses the Python standard library."""
from itertools import combinations
from pathlib import Path
import json

from proof_audit_checks import closure, distances, edge


def triangle_blocks(t, depth):
    graph = {}
    edge(graph, 0, 1)
    next_vertex = 2
    for _ in range(t - 1):
        active = [(0, 1)]
        for _ in range(depth):
            children = []
            for a, b in active:
                v = next_vertex
                next_vertex += 1
                edge(graph, a, v)
                edge(graph, v, b)
                children.extend(((a, v), (v, b)))
            active = children
    return graph


def boundary_chain(t, radius, cells):
    graph = {centre: set() for centre in range(cells)}
    next_vertex = cells
    witnesses = []
    for block in range(cells - 1):
        edge(graph, block, block + 1)
        for arm in range(t - 1):
            left, right = block, block + 1
            for _ in range(radius):
                new_left, new_right = next_vertex, next_vertex + 1
                next_vertex += 2
                edge(graph, left, new_left)
                edge(graph, right, new_right)
                edge(graph, new_left, new_right)
                left, right = new_left, new_right
            if arm == 0:
                witnesses.append(left)
            elif block == cells - 2 and arm == 1:
                witnesses.append(right)
    return graph, witnesses


def minor_exists(graph, t):
    """Exact small-instance check by two connected poles and t common neighbours.

    In a minor model, shrink a path inside each degree-two branch set to one
    vertex by extending the two poles along that path. The resulting poles
    are disjoint and connected and the selected vertices are outside both.
    """
    assert len(graph) <= 10
    sets = []
    for size in range(1, len(graph) - t):
        for vertices in combinations(graph, size):
            pole = set(vertices)
            if set(distances(graph, vertices[0], pole)) == pole:
                boundary = set().union(*(graph[v] for v in pole)) - pole
                if len(boundary) >= t:
                    sets.append((pole, boundary))
    for (a, neighbours_a), (b, neighbours_b) in combinations(sets, 2):
        if a.isdisjoint(b) and len(neighbours_a & neighbours_b) >= t:
            return True
    return False


def check_boundary(graph, witnesses, t, k, s):
    centres = range(s)
    dist = [distances(graph, centre) for centre in centres]
    partition = [set() for _ in centres]
    owner = {}
    for vertex in graph:
        minimum = min(row[vertex] for row in dist)
        nearest = [c for c in centres if dist[c][vertex] == minimum]
        assert minimum <= k and len(nearest) == 1
        owner[vertex] = nearest[0]
        partition[nearest[0]].add(vertex)
    for c, cell in enumerate(partition):
        within = distances(graph, c, cell)
        assert set(within) == cell and max(within.values()) == k
        endpoint = max(within, key=within.get)
        assert max(distances(graph, endpoint, cell).values()) == 2 * k
    quotient_edges = set()
    for vertex, neighbours in graph.items():
        others = {owner[v] for v in neighbours if owner[v] != owner[vertex]}
        assert others
        quotient_edges.update(tuple(sorted((owner[vertex], other))) for other in others)
    assert quotient_edges == {(i, i + 1) for i in range(s - 1)}
    assert len(graph) == s + 2 * k * (t - 1) * (s - 1)
    assert len(witnesses) == s
    for i, vertex in enumerate(witnesses):
        row = distances(graph, vertex)
        assert all(row[w] >= 2 * k + 1 for w in witnesses[i + 1:])


def main():
    report = {"single_closure": 0, "iterated_closure": 0,
              "boundary_voronoi_and_packing": 0, "exact_minor_checks": 0,
              "positive_minor_controls": 0}
    for t in range(3, 8):
        graph = {i: set() for i in range(t + 2)}
        for v in range(2, t + 2):
            edge(graph, 0, v)
            edge(graph, 1, v)
        assert minor_exists(graph, t)
        report["positive_minor_controls"] += 1
        budgets = [(h, 1) for h in range(2, 7)]
        budgets.extend(((2, 2), (2, 3), (3, 2), (3, 3), (4, 2)))
        for h, j in budgets:
            graph = triangle_blocks(t, j * (h - 1))
            active = {0, 1}
            for _ in range(j):
                active = closure(graph, active, h)
            assert active == set(graph)
            assert len(active) - 1 == 1 + (t - 1) * (2 ** (j * (h - 1)) - 1)
            key = "single_closure" if j == 1 else "iterated_closure"
            report[key] += 1
            if len(graph) <= 10:
                assert not minor_exists(graph, t)
                report["exact_minor_checks"] += 1
        for k in range(1, 6):
            for s in range(2, 7):
                graph, witnesses = boundary_chain(t, k, s)
                check_boundary(graph, witnesses, t, k, s)
                report["boundary_voronoi_and_packing"] += 1
                if len(graph) <= 10:
                    assert not minor_exists(graph, t)
                    report["exact_minor_checks"] += 1
    report["examples"] = {"closure_t4_h4": {"vertices": len(triangle_blocks(4, 3)),
                                             "affine_ratio": 22},
                          "boundary_t4_k2_s2": len(boundary_chain(4, 2, 2)[0]),
                          "boundary_t4_k2_s3": len(boundary_chain(4, 2, 3)[0])}
    report["all_checks_passed"] = True
    result = json.dumps(report, indent=2) + "\n"
    Path(__file__).with_name("extremal_results.json").write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
