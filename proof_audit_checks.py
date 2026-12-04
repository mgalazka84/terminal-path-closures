"""Reproducible finite checks; these do not prove the general theorems.

Uses only the Python standard library. The proof audit is separate from these
checks. Small-graph minor membership below is exact only for n <= 5.
"""
from collections import deque, Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import random
import time


def edge(g, a, b):
    g.setdefault(a, set()).add(b)
    g.setdefault(b, set()).add(a)


def distances(g, s, allowed=None):
    allowed = set(g) if allowed is None else allowed
    d, todo = {s: 0}, deque([s])
    while todo:
        v = todo.popleft()
        for w in g[v]:
            if w in allowed and w not in d:
                d[w] = d[v] + 1
                todo.append(w)
    return d


def closure(g, terminals, h):
    terminals = set(terminals)
    answer = set(terminals)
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
                    answer.update(new)
                else:
                    stack.append((w, new))
    return answer


def bound(h, t):
    if h <= 1:
        return Fraction(1)
    if h == 2:
        return Fraction(t)
    return 1 + (t-1)*2**(h-1)*(h-1)*Fraction(h-1, h-2)**(h-2)


def recurrence(h, t):
    a = 1
    for i in range(1, h):
        a *= 1+i*(t-1)
    return a


def partitions(items):
    if not items:
        yield ()
        return
    first, rest = items[0], items[1:]
    for p in partitions(rest):
        yield (frozenset([first]),) + p
        for i in range(len(p)):
            yield p[:i] + (p[i] | {first},) + p[i+1:]


def has_cycle_at_least_four(g):
    # K_{2,2}=C_4 is a minor exactly when such a simple cycle exists.
    for start in g:
        stack=[(start,(start,))]
        while stack:
            v,path=stack.pop()
            for w in g[v]:
                if w==start and len(path)>=4:
                    return True
                if w>start and w not in path:
                    stack.append((w,path+(w,)))
    return False


def small_graph_checks():
    count = Counter()
    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            g = {v: set() for v in range(n)}
            for j, (a, b) in enumerate(pairs):
                if mask >> j & 1:
                    edge(g, a, b)
            if len(distances(g, 0)) != n:
                continue
            count['connected_labelled_graphs'] += 1
            m = sum(map(len, g.values()))//2
            valid_t = [4]  # A K_{2,4} model needs at least six vertices.
            if n < 5 or max((len(g[a] & g[b]) for a,b in pairs), default=0) < 3:
                valid_t.append(3)  # At n=5 only a subgraph model is possible.
            if not has_cycle_at_least_four(g):
                valid_t.append(2)
            subsets = [frozenset(v for v in g if s >> v & 1) for s in range(1 << n)]
            connected = {}
            for Q in subsets[1:]:
                ds = [distances(g, v, Q) for v in Q]
                if all(len(d) == len(Q) for d in ds):
                    connected[Q] = min(max(d.values()) for d in ds)
                closures = {h: closure(g,Q,h) for h in range(5)}
                assert closures[0] == closures[1] == set(Q)
                assert closures[2] == set(Q) | {v for v in g if len(g[v] & Q) >= 2}
                for t in valid_t:
                    for h in range(1,5):
                        assert len(closures[h])-1 <= bound(h,t)*(len(Q)-1)
                        assert len(closures[h])-1 <= recurrence(h,t)*(len(Q)-1)
                        count['closure_and_recurrence_parameter_checks'] += 1
                    for h in (2,3):
                        second = closure(g,closures[h],h)
                        assert len(second)-1 <= bound(h,t)**2*(len(Q)-1)
                        count['iterated_closure_checks'] += 1
                X = set(g)-Q
                if all(not (g[x] & X) and len(g[x] & Q) >= 2 for x in X):
                    for t in valid_t:
                        assert len(X) <= (t-1)*(len(Q)-1)
                        count['affine_incidence_checks'] += 1
            for A, ra in connected.items():
                for B, rb in connected.items():
                    if A & B:
                        continue
                    crossing = sum(len(g[v] & B) for v in A)
                    border = sum(bool(g[v] & B) for v in A)
                    for t in valid_t:
                        assert border <= 1+ra*(t-1)
                        assert crossing <= (t+1+(ra+rb)*(t-1)**2)//2
                        count['pairwise_interface_checks'] += 1
            for p in partitions(list(g)):
                if not all(C in connected for C in p):
                    continue
                k = max(connected[C] for C in p)
                crossing = []
                for a,b in combinations(range(len(p)),2):
                    ends = {v for v in p[a] if g[v] & p[b]} | {v for v in p[b] if g[v] & p[a]}
                    if ends:
                        crossing.append((a,b,ends))
                for fmask in range(1,1 << len(crossing)):
                    S, W = set(), set()
                    for j,(a,b,ends) in enumerate(crossing):
                        if fmask >> j & 1:
                            S.update((a,b)); W.update(ends)
                    for t in valid_t:
                        assert len(W) <= len(S)+2*k*(t-1)*(len(S)-1)
                        count['global_boundary_checks'] += 1
    return dict(count)


def ear_graph(depth, cycle=False):
    active = [(0,1),(1,2),(2,3),(3,0)] if cycle else [(0,1)]
    g = {}
    for a,b in active:
        edge(g,a,b)
    nxt = len(g)
    for _ in range(depth):
        following = []
        for a,b in active:
            w=nxt; nxt+=1
            edge(g,a,w); edge(g,w,b)
            following += [(a,w),(w,b)]
        active = following
    return g


def explicit_closure_checks():
    values = []
    for h in range(2,8):
        g = ear_graph(h-2, cycle=True)
        C = closure(g,{0,2},h)
        assert C == set(g) and len(C)==2**h
        values.append({'h':h,'outerplanar_affine_ratio':len(C)-1})
    iterations = 0
    for h,j in [(2,1),(2,4),(3,1),(3,2),(3,3),(4,2),(5,2)]:
        g=ear_graph(j*(h-1)); Q={0,1}
        for _ in range(j):
            Q=closure(g,Q,h)
        assert Q==set(g) and len(Q)==2**(j*(h-1))+1
        iterations += 1
    theta = 0
    for t in range(2,10):
        for h in range(2,8):
            g={}; nxt=2
            for _ in range(t-1):
                path=[0]+list(range(nxt,nxt+h-1))+[1]; nxt+=h-1
                for a,b in zip(path,path[1:]): edge(g,a,b)
            assert closure(g,{0,1},h)==set(g)
            assert len(g)-1==1+(t-1)*(h-1)
            assert sum(map(len,g.values()))//2-len(g)+1 == t-2
            theta += 1
    return {'outerplanar_values':values,'iteration_instances':iterations,'theta_instances':theta}


def algorithm_lower_checks():
    count=Counter()
    for k in range(2,6):
        for t in range(3,7):
            for q in range(2,4):
                m=t-1; L=m*k; g={}; nxt=q+1; paths=[]
                for a in range(1,q+1):
                    for b in range(m):
                        p=[0]+list(range(nxt,nxt+2*k))+[a]; nxt+=2*k
                        for u,v in zip(p,p[1:]): edge(g,u,v)
                        for _ in range(L): edge(g,p[1],nxt); nxt+=1
                        paths.append((a,b,p))
                ds={v:distances(g,v) for v in g}
                balls={v:{w for w,d in ds[v].items() if d<=k} for v in g}
                centres=set(range(q+1))
                assert set().union(*(balls[v] for v in centres))==set(g)
                assert all(ds[a][b]>2*k for a,b in combinations(centres,2))
                selected=set()
                for a,b,p in paths:
                    for j in range(1,k+1):
                        predicted=1+q*m*k-(q*m-2)*j+L*(1+(q*m-1)*(j<=k-2))
                        assert len(balls[p[j]])==predicted
                        count['left_ball_formulas'] += 1
                    for d in range(k+1):
                        v=p[2*k+1-d]
                        assert len(balls[v])==1+m*k-(m-2)*d
                        count['right_ball_formulas'] += 1
                    for i in range(1,k+1):
                        witness=p[k+i]
                        best=max(len(balls[v]) for v in balls[witness])
                        winners={v for v in balls[witness] if len(balls[v])==best}
                        assert winners=={p[i]}
                        selected.update(winners)
                        count['unique_witness_choices'] += 1
                assert len(selected)==q*m*k
                count['parameter_instances'] += 1
                count['packing_and_domination_certificates'] += 1
    return dict(count)


def minimum_dominating_set(g, balls):
    vertices=list(g); full=(1 << len(g))-1
    masks={v:sum(1 << w for w in balls[v]) for v in g}
    for size in range(1,len(g)+1):
        for candidate in combinations(vertices,size):
            cover=0
            for v in candidate: cover |= masks[v]
            if cover==full: return set(candidate)
    raise AssertionError('No dominating set')


def localization_checks():
    count=Counter(); rng=random.Random(424)
    examples=[]
    for k in (2,3):
        for extra in (0,1,2):
            n=4*k+3+extra; g={}
            for i in range(n-1): edge(g,i,i+1)
            if extra:
                edge(g,n,n//2); n+=1
            examples.append((k,g))
        n=8*k+2; g={}
        for i in range(n): edge(g,i,(i+1)%n)
        examples.append((k,g))
    for k,g in examples:
        ds={v:distances(g,v) for v in g}
        assert max(max(d.values()) for d in ds.values())>=4*k
        balls={v:{w for w,d in ds[v].items() if d<=k} for v in g}
        M=minimum_dominating_set(g,balls)
        for ordering in [list(g),list(reversed(g)),rng.sample(list(g),len(g))]:
            ids={v:i for i,v in enumerate(ordering)}
            score=lambda v:(len(balls[v]),ids[v])
            D={max(balls[v],key=score) for v in g}
            cells={v:set() for v in M}
            for w in g:
                c=min(M,key=lambda v:(ds[w][v],-ids[v])); cells[c].add(w)
            for centre,C in cells.items():
                inside=distances(g,centre,C)
                assert len(inside)==len(C) and max(inside.values())<=k
                border={v for v in C if g[v]-C}
                vc=max((v for v in C if all(ds[v][w]<=k for w in C)),key=score)
                U=border|{vc}
                for _ in range(k): U=closure(g,U,3*k)
                assert D & C <= U
                count['cell_localizations'] += 1
            count['graph_identifier_instances'] += 1
    return dict(count)


def ladder_checks():
    cases=0
    for k in range(1,6):
        for m in range(2,7):
            g={i:set() for i in range(m)}; nxt=m; cells={i:{i} for i in range(m)}
            for a in range(m-1):
                rails=[]
                for centre in (a,a+1):
                    rail=[]
                    for j in range(-k,k+1):
                        v=centre if j==0 else nxt
                        if j: nxt+=1
                        cells[centre].add(v);rail.append(v)
                    for u,v in zip(rail,rail[1:]):edge(g,u,v)
                    rails.append(rail)
                for u,v in zip(*rails):edge(g,u,v)
            ds={c:distances(g,c) for c in cells}
            for c,C in cells.items():
                assert max(distances(g,c,C).values())==k
                assert all(ds[c][v]<ds[z][v] for v in C for z in cells if z!=c)
                assert all(g[v]-C for v in C)
            assert len(g)==m+4*k*(m-1)
            cases+=1
    return cases


def main():
    start=time.monotonic()
    result={
        'scope':'Finite verification only; general statements rely on mathematical proofs and the cited results.',
        'small_graphs':small_graph_checks(),
        'explicit_closures':explicit_closure_checks(),
        'algorithm_lower_bound':algorithm_lower_checks(),
        'CHW_localization':localization_checks(),
        'ladder_equality_instances':ladder_checks(),
    }
    assert bound(6,3)==Fraction(3129,4)
    assert 1+(1+2*2*(3-1))*bound(6,3)**2==Fraction(88115785,16)
    result['exact_constants']={'b_6_3':'3129/4','delta_2_3':'88115785/16'}
    result['all_checks_passed']=True
    result['elapsed_seconds']=round(time.monotonic()-start,2)
    target=Path(__file__).with_name('proof_audit_results.json')
    target.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    main()
