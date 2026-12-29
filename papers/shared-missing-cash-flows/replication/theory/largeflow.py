def exact_large(weights, inc):
    """Edmonds-Karp with unbounded Python integers, used only above the native cap."""
    from collections import deque

    n = len(weights)
    source, sink = n, n + 1
    rem = [{} for _ in range(n + 2)]

    def edge(a, b, c):
        rem[a][b] = rem[a].get(b, 0) + c
        rem[b].setdefault(a, 0)

    inf = 1 + sum(map(abs, weights))
    for i, w in enumerate(weights):
        if w > 0:
            edge(source, i, w)
        if w < 0:
            edge(i, sink, -w)
        for j, connected in enumerate(inc[i]):
            if i != j and connected:
                edge(i, j, inf)
    total = 0
    while True:
        prev = {source: source}
        q = deque([source])
        while q and sink not in prev:
            i = q.popleft()
            for j, v in rem[i].items():
                if v and j not in prev:
                    prev[j] = i
                    q.append(j)
        if sink not in prev:
            return total
        j = sink
        d = inf
        while j != source:
            i = prev[j]
            d = min(d, rem[i][j])
            j = i
        j = sink
        while j != source:
            i = prev[j]
            rem[i][j] -= d
            rem[j][i] += d
            j = i
        total += d
