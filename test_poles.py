"""Finite checks for Section 6; all simple labelled blocks of orders 3..6.
Checks common links, witness directions, and retained incidence.
Run: python test_poles.py. Standard library, Python 3.10+.
"""
from collections import Counter
from itertools import combinations, permutations


def check(condition, data):
    if not condition:
        raise AssertionError(data)


def connected(G, omitted):
    remaining=set(range(len(G))).difference(omitted)
    stack=[remaining.pop()]
    while stack:
        v=stack.pop()
        new=G[v] & remaining
        stack.extend(new)
        remaining.difference_update(new)
    return not remaining


def edge(i,j):
    return (i,j) if i<j else (j,i)


def orders(vertices,graph,first,last):
    for perm in permutations(sorted(vertices-{first,last})):
        order=[first,*perm,last]
        if all(graph[i]&set(order[:p]) and graph[i]&set(order[p+1:])
               for p,i in enumerate(order) if i not in {first,last}):
            return order
    raise AssertionError(('no order',vertices,graph,first,last))


def build(B,H,special,cnt):
    n=len(B); t=len(special); regular=set(range(n))-special
    data=(B,H,special)
    if not regular:
        cnt['inactive']+=1
        return
    forced=[{},{}]; common=set()
    if t<=1:
        cnt['cycle']+=1
        first=min(special or {0}); order=[first,min(H[first])]
        while len(order)<n:
            order.append(next(iter(H[order[-1]]-{order[-2]})))
        check(order[0] in H[order[-1]] and len(set(order))==n,data)
        common.update(edge(i,j) for i,j in zip(order,order[1:]))
        forced=[{order[-1]:order[-2]},{order[0]:order[1]}]
    else:
        skeleton={i:set() for i in special}; paths=[]
        for a in sorted(special):
            for b in sorted(H[a]):
                path=[a,b]
                while path[-1] not in special:
                    path.append(next(iter(H[path[-1]]-{path[-2]})))
                z=path[-1]; check(z!=a,data); skeleton[a].add(z)
                if a<z and len(path)>2:
                    paths.append(path)
                    common.update(edge(i,j) for i,j in zip(path[1:-1],path[2:-1]))
        p=len(paths); check(p>0,data)
        cnt['one path' if p==1 else 'multiple paths']+=1
        first=paths[0][0]
        last=paths[0][-1] if p==1 else paths[1][-1]
        if last==first:
            paths[1].reverse(); last=paths[1][-1]
        order=orders(special,skeleton,first,last)
        for path in paths[2:]:
            if order.index(path[0])>order.index(path[-1]):
                path.reverse()
            pos=order.index(path[0])+1
            order[pos:pos]=path[1:-1]
        order[1:1]=paths[0][1:-1]
        if p>=2:
            order[-1:-1]=paths[1][1:-1]
        tail=paths[1 if p>=2 else 0][-2]
        forced=[{last:tail},{first:paths[0][1]}]
        common.add(edge(first,paths[0][1]))
        if p>=2 or t==2:
            common.add(edge(last,tail))
        if first not in H[last]:
            cnt['nonadjacent poles']+=1
    check(len(order)==len(set(order))==n,data)
    witnesses=set()
    for rev,seq in enumerate((order,order[::-1])):
        parent={}; colour={seq[0]:0}; tree=set(); picked={}
        for pos,i in enumerate(seq[1:],1):
            earlier=H[i].intersection(seq[:pos]); later=H[i].intersection(seq[pos+1:])
            check(earlier and (pos==n-1 or later),data)
            parent[i]=forced[rev].get(i,min(earlier))
            check(parent[i] in earlier,data)
            tree.add(edge(i,parent[i])); colour[i]=1-colour[parent[i]]
            other=B[i].intersection(seq[pos+1:])
            if i in regular and len(other)==1:
                picked[i]=next(iter(other))
        check(common<=tree,data)
        if t>=2:
            # In the one-path case one end may be paid separately.
            unpaid={i for i,j in parent.items() if edge(i,j) not in common}
            if p>=2:
                check(len(unpaid&special)==t-2 and len(unpaid&regular)==p-1,data)
        picked={i:j for i,j in picked.items() if parent.get(j)==i and edge(i,j) in common}
        witnesses.update(edge(i,j) for i,j in picked.items())
        for parity in (0,1):
            reserved={i for i in picked if colour[i]==parity}
            retained={edge(i,j) for i,j in parent.items() if i not in reserved}
            for i in reserved:
                check(sum(i in e for e in retained)==1 and seq.index(i)>0,data)
                cnt['odd witness tests']+=1
    check(witnesses==common,data)
    cnt['common edges']+=len(common)


def run(n):
    vertices=set(range(n)); possible=list(combinations(range(n),2)); cnt=Counter()
    for mask in range(1<<len(possible)):
        if mask.bit_count()<n:
            continue
        B=[set() for _ in range(n)]
        for bit,(i,j) in enumerate(possible):
            if mask>>bit&1:
                B[i].add(j);B[j].add(i)
        if min(map(len,B))<2 or not all(connected(B,{i}) for i in vertices):
            continue
        cnt['blocks']+=1
        H=[row.copy() for row in B]
        for i,j in possible:
            if j in B[i] and not connected(B,{i,j}):
                H[i].remove(j);H[j].remove(i)
        check(all(connected(H,{i}) for i in vertices),B)
        optional=[i for i in vertices if len(H[i])==2]
        for size in range(len(optional)+1):
            for regular in combinations(optional,size):
                cnt['special assignments']+=1
                build(B,H,vertices-set(regular),cnt)
    print('n =',n,sorted(cnt.items()))
    return cnt


if __name__=='__main__':
    total=sum((run(n) for n in range(3,7)),Counter())
    check(total['blocks']==1+10+238+11368,total)
    print('Total:',sorted(total.items()))
    print('PASS: finite structural checks.')
