"""Competition uses unit-core overlap, not whole-array bounding spans."""


def conflict_graph(candidates):
    graph = [set() for _ in candidates]
    events = []
    for i, c in enumerate(candidates):
        for a, b in c["core"]:
            events.append((a, b, i))
    events.sort()
    active = []
    for a, b, i in events:
        active = [x for x in active if x[1] > a]
        for x, y, j in active:
            if i != j and min(b, y) - a >= 0.5 * min(b - a, y - x):
                graph[i].add(j)
                graph[j].add(i)
        active.append((a, b, i))
    return graph
