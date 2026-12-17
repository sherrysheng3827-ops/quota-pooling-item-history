"""Independent finite-horizon checks for the ASMBI manuscript, Python 3.9+.

Run python independent_theory.py with no arguments. No third-party dependencies
or data files are needed. The examples use the parameters of Section 2.4.
Integer scores are in thousandths. p is a fraction and d is in thousandths
(15 denotes 1.5 percentage points). Published entries are used only in tests.
"""
from fractions import Fraction as Q
from math import comb, lcm
from functools import lru_cache


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def make_law(p, d):
    den = lcm(5, 2 * p.denominator)
    t = int(p * den) // 2
    mass = den - 2 * (den // 5 + t), den // 5, den // 5, t, t
    o = 5, 50, 50, 150, 150
    a = 5, 20, 80, 150-d, 150+d
    law = tuple(zip(mass, o, a))
    check(0 <= d < 70 and min(mass) >= 0 and sum(mass) == den, 'probability law')
    for x in set(o):
        check(sum(m*(y-u) for m,u,y in law if u == x) == 0, 'E[A|O] = O')
    return den, law


def menu(law, column):
    # Enumerate actions: admit the whole set of types above each score break.
    # Prefixes of the decreasing order suffice, since all slots are identical.
    actions = [(0, 0)]
    for x in sorted({row[column] for row in law}, reverse=True):
        mass, reward = actions[-1]
        extra = sum(row[0] for row in law if row[column] == x)
        actions.append((mass + extra, reward + x * extra))
    return actions


def optimum(actions, wait, after, unit, den):
    # Integer value at this depth equals 1000 * den**r times expected hits.
    # Choosing the smallest admitted mass on a tie rejects marginal ties.
    return max(((den-q)*wait + q*after + unit*y, -q, y)
               for q,y in actions)


def forward(path, initial, den, col):
    # State frequencies are unnormalised sequence counts.
    dist = {initial:1}
    total = 0
    for add, records in path[::-1]:
        new = {}
        total *= den
        for balance, freq in dist.items():
            q, gain = records[balance][col]
            total += freq * gain
            for move, mass in ((0, den-q), (1, q)):
                if mass:
                    nxt = balance+add-move
                    new[nxt] = new.get(nxt, 0) + mass * freq
        dist = new
    check(sum(dist.values()) == den**len(path), 'probability conservation')
    return total


def integer_dp(n, k, p, d, carry=False):
    den, law = make_law(p, d)
    acts_o, acts_a = menu(law, 1), menu(law, 2)
    if carry:
        check(n == 10*k, 'carryover quota')
    # Indexed by stock just after the release at each visit.
    level = [(0,0,0)] * (k+1)
    unit = 1
    path = []
    for visit in range(n, 0, -1):
        add = int(carry and visit < n and visit % 10 == 0)
        maxstock = (visit-1)//10 + 1 if carry else k
        nxt = [tuple(den*x for x in level[add])]
        moves = [((0,0),)*3]
        for j in range(1, maxstock+1):
            wo, wa, wf = level[j+add]
            eo, ea, ef = level[j+add-1]
            vo, mo, yo = optimum(acts_o, wo, eo, unit, den)
            va, ma, ya = optimum(acts_a, wa, ea, unit, den)
            z, t = wo-eo, wa-ea
            m = y = gap = 0
            for weight, x, u in law:
                i, r = (x*unit > z), (u*unit > z)
                if r:
                    m += weight
                    y += weight * u
                if i != r:
                    gap += weight * abs(u*unit - z)
            f = (den-m)*wf + m*ef + y*unit
            check(vo <= f <= va, 'L and W bounds')
            check(f-vo == (den-m)*(wf-wo)+m*(ef-eo)+gap, 'S10 and S14')
            # This verifies both the secant coefficient and its weighted
            # difference identity by cross-multiplication, without division.
            ca_z = unit*y - m*z
            ca_t = unit*ya + ma*t
            if t != z:
                num, div = ca_z-ca_t, t-z
                check(0 <= num*div <= den*div*div, 'S8 secant range')
            else:
                num, div = m, 1
            check((va-vo-gap)*div == (den*div-num)*(wa-wo)+num*(ea-eo),
                  'S8 secant formula')
            nxt.append((vo, va, f))
            moves.append(((-mo,yo),(-ma,ya),(m,y)))
        path.append((add,moves))
        level, unit = nxt, unit*den
    start = 1 if carry else k
    for col, total in enumerate(level[start]):
        check(forward(path,start,den,col) == total, 'forward totals')
    return tuple(Q(10*x, n*unit) for x in level[start])


def moments(n, k, p):
    a, b = p.numerator, p.denominator
    sf = rp = 0
    for i in range(n+1):
        num = comb(n,i)*a**i*(b-a)**(n-i)
        sf += num*max(k-i,0)
        rp += num*min(k,max(i-k,0))
    return Q(sf,b**n), Q(rp,b**n)


@lru_cache(maxsize=None)
def audit(n, p, d):
    k = n//10
    vo, va, f = integer_dp(n,k,p,d)
    sf, rp = moments(n,k,p)
    upper = (750*sf + 20*d*rp)/n
    check(0 <= f-vo <= va-vo <= upper,'upper bound for finite tier')
    return sf, rp, f-vo, va-vo, upper


def rounded(values, expected, digits):
    got = [format(float(x),'.%df'%digits) for x in values]
    check(got == expected.split(), (got, expected))


def fixed_examples():
    s9 = {(5,10):'0.5987 44.9053 10.8529',(5,50):'2.5537 38.3055 12.9098',
          (5,200):'10.0019 37.5073 14.3146',(15,10):'0.1969 14.7656 2.1447',
          (15,50):'0.1755 2.6331 0.5539',(15,200):'0.0313 0.1173 0.0292'}
    s16 = {5:'10.8529 11.0211 14.3146 37.5073 0.1683 26.6544',
           15:'2.1447 0.0166 0.0292 0.1173 -2.1280 -2.0274'}
    s21 = {(0,5):'10.8529 14.3146 3.4617',(0,15):'2.1447 0.0292 -2.1154',
           (30,5):'10.8529 14.3159 3.4630',(30,15):'2.4848 11.3784 8.8937'}
    for (pct,n), want in s9.items():
        p = Q(pct,100)
        sf, _, _, value, upper = audit(n,p,0)
        rounded([sf,upper,value],want,4)
        check(300*max(Q(1,10)-p,0) == (15 if pct==5 else 0),'S9 limit')
    h = {}
    for d in (0,15,30):
        for p in (Q(1,40),Q(1,20),Q(1,10),Q(3,20)):
            pct = p*100
            short = integer_dp(10,1,p,d)
            carry = integer_dp(200,20,p,d,True)
            pool = integer_dp(200,20,p,d)
            for i in (0,1):
                check(short[i] <= carry[i] <= pool[i],'S<=C<=P')
            g = short[1]-short[0]
            sf, rp, lower, gp, upper = audit(200,p,d)
            h[d,pct] = gp-g
            if (d,pct) in s21:
                rounded([g,gp,gp-g],s21[d,pct],4)
                rounded([sf,rp],'10.002 0.002' if pct==5 else '0.031 9.974',3)
            if d == 0 and pct in s16:
                rounded([g,lower,gp,upper,lower-g,upper-g],s16[pct],4)
                if pct == 5:
                    min_h1 = lower-g
                else:
                    max_h2 = upper-g
            print('d=%3.1f pp p=%4.1f%%  GS=%11.7f GP=%11.7f H=%11.7f' %
                  (d/10,float(pct),float(g),float(gp),float(gp-g)))
    rounded([h[0,Q(5,2)],h[0,5],h[0,15]],'4.84 3.46 -2.12',2)
    rounded([h[30,5],h[30,10],h[30,15]],'3.46 -1.47 8.89',2)
    delta = h[0,5]-h[0,15]
    lower = min_h1-max_h2
    rounded([lower,delta],'2.196 5.577',3)
    check(0 < lower <= delta,'S12 attenuation')
    print('S12  lower=%.9f  Delta=%.9f' % (float(lower),float(delta)))
    print('PASS: S, C, P, state identities, S9/S16/S21 and Section 2.4.')


def boundary_share(p):
    # Exact integer comparison for the two examples with d=1.5 pp.
    # Only the signs of the optimal values are needed at these points.
    den, law = make_law(p,15)
    def raw(n,k,col):
        actions = menu(law,col)
        v = [0]*(k+1)
        unit = 1
        for i in range(n):
            old = v
            v = [0] + [max((den-q)*old[b]+q*old[b-1]+unit*y
                          for q,y in actions) for b in range(1,k+1)]
            unit *= den
        return v[k]
    return raw(200,20,2)-raw(200,20,1)-20*(raw(10,1,2)-raw(10,1,1))*den**190


def roots():
    s = [boundary_share(Q(i,2000)) > 0 for i in range(50,301)]
    crossings = [50+i for i,(x,y) in enumerate(zip(s,s[1:])) if x != y]
    check(len(crossings) == 2 and s[0] and s[-1], 'Figure 2 sign grid')
    for i, target in zip(crossings,['7.38','13.12']):
        a, b = Q(i,2000), Q(i+1,2000)
        left = boundary_share(a)
        check(left*boundary_share(b)<0,'opposite endpoint signs')
        for _ in range(18):
            c = (a+b)/2
            if boundary_share(c)*left>0:
                a = c
            else:
                b = c
        rounded([100*a,100*b],target+' '+target,2)
        print('Sign change in p: %.9f%% to %.9f%%' % (100*float(a),100*float(b)))
    print('PASS: two sign changes on the 251-point slice at d=1.5 pp.')


if __name__ == '__main__':
    fixed_examples()
    roots()

