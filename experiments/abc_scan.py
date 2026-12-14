#!/usr/bin/env python3
"""Deterministic baseline: positive coprime triples a<=b, a+b=c<=limit."""
import argparse
import heapq
import json
import math


def radicals(limit):
    rad = [1] * (limit + 1)
    for p in range(2, limit + 1):
        if rad[p] == 1:
            for n in range(p, limit + 1, p):
                rad[n] *= p
    return rad


def scan(limit, top):
    if limit < 2 or top < 1:
        raise ValueError('limit >= 2 and top >= 1 required')
    rad = radicals(limit)
    count, heap = 0, []
    for c in range(2, limit + 1):
        for a in range(1, c // 2 + 1):
            if math.gcd(a, c) != 1:
                continue
            b = c - a
            r = rad[a] * rad[b] * rad[c]
            q = math.log(c) / math.log(r)
            count += 1
            row = (q, a, b, c, r)
            if len(heap) < top:
                heapq.heappush(heap, row)
            elif row > heap[0]:
                heapq.heapreplace(heap, row)
    return {'limit': limit, 'pair_convention': '1 <= a <= b; gcd(a,b)=1', 'count': count, 'top': [dict(quality=q,a=a,b=b,c=c,radical=r) for q,a,b,c,r in sorted(heap, reverse=True)]}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=1000)
    parser.add_argument('--top', type=int, default=10)
    args = parser.parse_args()
    print(json.dumps(scan(args.limit, args.top), indent=2))
