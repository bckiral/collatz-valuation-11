"""Exact affine certificate checks and sample forward replays for Valuation 11.

The universal argument is in the manuscript. This checks the finite tail
partition, congruences and affine inequalities and replays sample orbits.
Generated with ChatGPT; no independent human verification is claimed.
"""

from fractions import Fraction as F

def need(ok, msg):
    if not ok:
        raise ValueError(msg)

# Variable a = 2**(v-2)*u. Use a = a0 + M*q, a0 positive.
# h=0 means suffix OEE after the reversible EE O**(v-2) prefix.
# h=1 or 2 means suffix w after an exact prefix to z_h.
rows = [(1,9,0,'OEE',F(24)), (2,9,1,'EE',F(12)),
        (5,9,2,'EEEE',F(72)), (7,9,1,'',F(3)),
        (8,9,2,'EEEE',F(72))]
rows += [((r+1)//3, mod//3, 1, w, c) for r,mod,w,c in [
    (38,81,'EEO',F(8)), (65,81,'OEEE',F(16)),
    (11,243,'OEEEOE',F(64,3)), (92,243,'EEOEEOEE',F(256,3)),
    (173,243,'EEOOE',F(32,3))]]
covered = {r:0 for r in range(2,162,2) if r%3}
for a0,M,h,w,c in rows:
    for r in covered:
        covered[r] += (r-a0)%M == 0
    # a is even; use the first positive even value in the class.
    if a0%2:
        a0 += M
    M *= 2
    initial = {0:F(9), 1:F(3), 2:F(9,2)}[h]
    A,B = initial*a0-1, initial*M
    need(A.denominator == B.denominator == 1 and A > 0, 'prefix affine')
    A,B = int(A),int(B)
    for x in w:
        if x == 'E':
            A,B = 2*A,2*B
        elif x == 'O':
            need(A%3 == 2 and B%3 == 0, 'odd inverse guard')
            A,B = (2*A-1)//3,2*B//3
        else:
            raise ValueError('word')
        need(A > 0, 'inverse positivity')
    need(A%27 == 20 and B%27 == 0, 'target membership')
    need(F(B,M) == c and F(A)-c*a0 <= -1, 'affine coefficients')
    need(c*2**11 < 3**11, 'uniform strict descent')
need(set(covered.values()) == {1}, 'partition')

def T(x):
    return x//2 if x%2 == 0 else (3*x+1)//2

count = 0
for v in (11,12,13,14,31,127):
    for u in range(1,650):
        if u%3 == 0 or 3**v*u%4 != 1:
            continue
        a = 2**(v-2)*u
        R = (3**v*u-1)//4
        line, = (row for row in rows if (a-row[0])%row[1] == 0)
        _,_,h,w,_ = line
        if h == 0:
            z,steps = 9*a-1,v
        else:
            z,steps = 2**(v-h-1)*3**h*u-1,v-h+1
        m = z
        for x in w:
            if x == 'E':
                m *= 2
            else:
                need(m%3 == 2, 'sample odd inverse')
                m = (2*m-1)//3
        need(0 < m < R and m%27 == 20, 'sample outcome')
        y = m
        for _ in range(steps+len(w)):
            y = T(y)
        need(y == R, 'sample forward replay')
        count += 1
print('10 affine rows and', count, 'forward replays pass.')
