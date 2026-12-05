"""One-sided binomial confidence limits, conditional distance bounds and resource models."""
from decimal import Decimal as D, ROUND_FLOOR, ROUND_CEILING, localcontext
from functools import lru_cache
from math import ceil, factorial

# log(2*pi)/2, the normalizing constant in Stirling's expansion.
HALF_LOG_TAU = D("0.9189385332046727417803297364056176398613974736377834128171515404827656959272603976947432986359541976220056466246")

@lru_cache(None)
def log_factorial(n):
    if n < 4096:
        return D(factorial(n)).ln()
    # Bernoulli recurrence. At n >= 4096 the first omitted term is below 1e-130.
    from fractions import Fraction
    from math import comb
    bernoulli = [Fraction(1)]
    x = D(n)
    value = (x + D(".5")) * x.ln() - x + HALF_LOG_TAU
    for j in range(1, 45):
        b = -sum(comb(j+1, i)*v for i, v in enumerate(bernoulli))/(j+1)
        bernoulli.append(b)
        if j % 2 == 0:
            value += D(b.numerator)/D(b.denominator*j*(j-1))/x**(j-1)
    return value

@lru_cache(None)
def cp99(k, n):
    """Solve P[Bin(n,p) <= k] = 0.01 using a scaled lower-tail sum and Newton steps."""
    if type(k) is not int or type(n) is not int or not 0 <= k <= n or n <= 0:
        raise ValueError('invalid binomial counts')
    with localcontext() as ctx:
        ctx.prec = 112
        if k == n:
            return D(1)
        if k == 0:
            p = 1 - (D(".01").ln()/n).exp()
        else:
            log_comb = log_factorial(n)-log_factorial(k)-log_factorial(n-k)
            lo, hi = D(0), D(1)
            p = min((D(k)+D("2.32")*(D(k)*(n-k)/n).sqrt()+2)/n, (1+D(k)/n)/2)
            for _ in range(48):
                q = 1-p
                mass = (log_comb+k*p.ln()+(n-k)*q.ln()).exp()
                term = total = D(1)
                odds = q/p
                for j in range(k, 0, -1):
                    term = term*j/(n-j+1)*odds
                    total += term
                    if term < D('1e-107'):
                        break
                delta = (total-D('.01')/mass)*q/(n-k)
                if abs(delta) < p*D('1e-97'):
                    p += delta
                    break
                if delta > 0:
                    lo = p
                else:
                    hi = p
                candidate = p + delta
                p = candidate if lo < candidate < hi else (lo+hi)/2
            else:
                raise ArithmeticError('CP99 failed to converge')
        ctx.prec = 90
        return +p

def bounds(p, windows):
    with localcontext() as ctx:
        ctx.prec = 90
        return {'sparse': min(D(1), 2*(windows*p).sqrt()),
                'general': min(D(1), 2*windows*p.sqrt())}

def hardware(q, ccx):
    """Table 6, unprimed time in seconds and physical qubits before display rounding."""
    seconds = ccx*1.5e-5
    volume = q*seconds/1e-6
    distance = 1
    while 0.1*volume*0.1**((distance+1)//2) > .01:
        distance += 2
    blocks = ceil(q/16)
    ion = 207*(ceil(q/24)+69-ceil(1450/24))+24*120+12*8+4*207+4*319+34
    return {'planar': (3*q*(distance+1)**2+.05*8*ccx/seconds, seconds),
            'yoked_storage': (315*q+25000, None),
            'cat': (ceil(29588*q/1462), 3600*ccx/2**25.8),
            'trapped_ion': (ion, ccx*75251329/40420330*.0294958),
            'pinnacle': (1620*blocks+5430, (7*ccx/.9+16*blocks)*26e-6)}
def directed_cdf(k,n,denominator,precision=100):
    """Positive rational summation with outward-rounded interval arithmetic.

    Each term is comb(n,j)*(m-1)**(n-j)/m**n. The integer power
    is computed by interval exponentiation, avoiding Decimal's non-directed pow.
    """
    def endpoint(rounding):
        with localcontext() as ctx:
            ctx.prec=precision;ctx.rounding=rounding
            # All factors in q=(m-1)/m and p/q=1/(m-1) are positive.
            q=D(denominator-1)/D(denominator)
            power=D(1); base=q; exponent=n
            while exponent:
                if exponent & 1: power=power*base
                base=base*base;exponent//=2
            term=power;total=term
            for j in range(k):
                term=term*D(n-j)/D(j+1)/D(denominator-1)
                total+=term
            return +total
    return endpoint(ROUND_FLOOR),endpoint(ROUND_CEILING)
