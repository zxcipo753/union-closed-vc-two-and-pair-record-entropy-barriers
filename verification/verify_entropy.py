"""Rational enclosures for the entropy comparisons in REPORT.md. Python 3.8+."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


class Interval:
    """Closed rational interval; only addition and scalar products are needed."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        check(self.lo <= self.hi, "inverted interval")

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scalar):
        ends = [scalar * self.lo, scalar * self.hi]
        return Interval(min(ends), max(ends))


def unit_log(x):
    check(1 <= x <= 2, "log reduction left [1,2]")
    t = (x - 1) / (x + 1)
    terms = 36
    partial = 2 * sum(t ** (2 * i + 1) / (2 * i + 1) for i in range(terms))
    tail = 2 * t ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))
    return Interval(partial, partial + tail)


@lru_cache(maxsize=None)
def log(x):
    x = F(x)
    check(x > 0, "log argument must be positive")
    e = x.numerator.bit_length() - x.denominator.bit_length()
    u = x / F(2) ** e
    if u < 1:
        u *= 2
        e -= 1
    return unit_log(u) + e * unit_log(F(2))


def h(x):
    check(0 <= x <= 1, "binary entropy argument")
    if x in (0, 1):
        return Interval(0)
    return (-x) * log(x) + (x - 1) * log(1 - x)


def strictly_between(interval, lower, upper, name):
    check(F(lower) < interval.lo and interval.hi < F(upper), name)
    print("{} in ({}, {})".format(name, lower, upper))


def frozen_balance(p):
    s = 1 - p
    gamma = 2 * s - 1
    theta = (F(1, 2) - s * s) / (s - s * s) - F(".014")
    r = 1 - theta
    experiments = [(F(".03"), F(1, 4)), (F(".97"), F(1, 8))]
    a = sum(w * b for w, b in experiments)
    nu = (1 - (1 - a) * (1 + gamma)) / gamma
    d0 = h(s * s) - h(s)
    mean = theta * s + r * s * s
    f = sum(w * h(s * s + 2 * b * s * (1 - s)) for w, b in experiments) - h(s)
    return (f + nu * d0 + F("9.55") * (d0 + gamma * (h(mean) - h(s)))
            - theta * F(".000072") - r * F(".00145"))


def hprime(x):
    return log((1 - x) / x)


def pair_envelope():
    # The concave graph lies below its tangent at the rational x.
    # After this substitution the maximum over [0,1/4] is at an endpoint.
    for p, x, multiplier in [
        (".39", ".47472", "6.50"), (".395", ".45753", "1.82"),
        (".40", ".43907", ".84"), (".42", ".34975", ".011"),
    ]:
        s, x, t = 1 - F(p), F(x), F(multiplier)
        gamma = 2 * s - 1
        d0 = h(s*s) - h(s)
        slope_t = d0 + gamma * (log(2) - h(s))
        check(slope_t.hi < 0, "bad sign for the multiplier")
        for a in (F(0), F(1, 4)):
            b = s*s + 2*a*s*(1-s)
            bound = (h(x) + (b-x) * hprime(x) - h(s*s)
                     + (2*s*a/gamma) * d0 + t * slope_t)
            check(bound.hi < 0, "pair-mixture tangent upper bound at " + p)
        print("pair-coefficient envelope strictly negative at p={}, T>={}".format(p, multiplier))

    def criterion(p):
        s = 1 - F(p)
        return h(s*s) - h(s) + ((1-s)*(2*s-1)) * hprime(s*s)

    endpoint = F(61, 100)
    check(hprime(endpoint ** 2).lo > F(1, 2), "slope for root uniqueness")
    check((3-2*endpoint)/2 - 2*(2*endpoint-1)/F(3, 4) > 0,
          "criterion monotonicity on the full interval")
    strictly_between(criterion(".42320"), ".00001204590", ".00001204593",
                     "sign criterion at .42320")
    strictly_between(criterion(".42321"), "-.00000052451", "-.00000052448",
                     "sign criterion at .42321")
    for p in (".42320", ".42321", ".45"):
        s = 1 - F(p)
        d0 = h(s*s) - h(s)
        for j in (2, 3, 5, 10, 16):
            a = F(1, 2**j)
            actual = h(s*s + 2*a*s*(1-s)) - h(s*s) + (2*s*a/(2*s-1)) * d0
            if p != ".42320":
                check(actual.hi < 0, "dyadic orientation above the threshold")
            elif j == 16:
                check(actual.lo > 0, "dyadic orientation below the threshold")
    print("optimized zero-debit pair-coefficient transition in (0.42320, 0.42321)")


def witness():
    n, labels, tags, k = 10 ** 14, 10 ** 9, 128, 8
    rho, cutoff = F(39, 100), F(62, 100)
    check(1 - rho < cutoff < 2 * rho - rho ** 2, "layer positions")
    check(1 <= n // 2 <= 2 * n * rho and n * rho < n // 2, "middle rank")
    low = n * h(rho) - log(n + 1)                  # lower bound for log L
    high = n * h(cutoff) + labels * log(2)         # upper bound for log B
    universe = (n + labels) * log(2)               # upper bound for log D
    gap, excess = low - high, universe - low
    check(gap.lo > 40 * log(10).hi, "upper-layer probability")
    delta = F(1, 10 ** 40)
    p = rho + (1 - rho) * F(tags, labels)
    check((1 - delta) * p > F(".3900000780") and p + delta < F(".3900000782"),
          "visible frequency")
    tail = (rho * (1 - rho)) ** 2 / ((n - 1) * (2 * rho - rho ** 2 - cutoff) ** 2)
    check(tail < F(91, 10 ** 13), "two-parent escape probability")
    check(labels - k * tags >= 128 and n * (1 - rho) >= 256
          and 2 * n * (cutoff - rho) >= 300, "mask exponent cutoffs")
    # The weaker rate .49 also treats a uniform prefix of at least half the
    # visible cells. Couple it to the Bernoulli mask using a uniform ordering.
    rate = F(49, 100)
    prefix_factor = 4 * rate * (1 - rate)
    check(prefix_factor == F(2499, 2500), "prefix Chernoff factor")
    check(F(n * labels, 5000) > 42 * log(10).hi, "prefix domination error")
    prefix_error = F(1, 10 ** 42)
    mask_error = ((n + k * tags + k * n) * (1 - rate) ** 128
                  + comb(k, 2) * tags ** 2 * (1 - rate ** 2) ** 300 + prefix_error)
    bad = k * delta + comb(k, 2) * (F(tags ** 2, labels) + tail) + mask_error
    check(bad < F(".00046"), "pool failure probability")
    deficit = F(1 - bad, 2) * gap - bad * excess - log(3)
    check(deficit.lo > F(23, 10000) * n, "masked-count entropy deficit")
    middle_gain = (1 - delta) * (n * (log(2) - h(rho)) - log(n + 1))
    check(middle_gain.lo > F(24, 1000) * n, "fixed-overlap entropy gain")
    check(labels - tags >= 256, "trace exponent cutoff")
    trace_error = delta + (n + labels) * (1 - rate) ** 256 + prefix_error
    e = F(1, 10 ** 39)
    check(trace_error < e, "common-trace error probability")
    trace_cost = e * (1 + 39 * log(10) + universe)
    check(trace_cost.hi < F(1, 10 ** 24), "common-trace entropy change")
    check(tail < bad and deficit.lo > 24 * log(10).hi,
          "arbitrary mixture of count pools, independent unions, and common traces")
    # Under two fair subsets the unconditioned visible frequency is 3/4.
    # Remove invalid pairs and all but one preimage of the all-one word.
    removed = (1 / (4 * n * (F(1, 2) - rho) ** 2)
               + F(labels, 4) / (F(labels, 2) - tags) ** 2 + 2 * F(1, 2) ** 128)
    check(n >= 128 and labels >= 128 and removed < F(1, 10 ** 8), "exact closure")
    print("finite witness n=10^14, M=10^9, s=128, 2<=k<=8, every j>=2, retention >=1/2")
    print("frequency in (0.3900000780, 0.3900000782); iid escape < 9.1e-12")
    print("pool entropy loss > 23n/10000; fixed-overlap entropy gain > 3n/125")
    print("common-trace absolute entropy change < 1e-24 nat")
    print("same bounds for uniform prefixes of at least half the cells; all mixture gains < 2e-24 nat")
    print("uniform exact union closure: |p_max-3/4| < 1e-8")


def rank_optimization():
    # Distinct union ranks have disjoint output supports. Maximizing entropy
    # on a specified face amounts to counting the points at its active ranks.
    n, r = 20, 8
    sizes = [comb(n, b) for b in range(r, 2 * r + 1)]
    check(sum(sizes) == 909245 and max(sizes) == 184756, "rank counts")
    for s in range(1, len(sizes) + 1):
        optimum = sum(sorted(sizes, reverse=True)[:s])
        face_values = [sum(face) for face in combinations(sizes, s)]
        check(max(face_values) == optimum, "union of simplex faces")
        probabilities = [F(v, optimum) for v in sorted(sizes, reverse=True)[:s]]
        check(sum(probabilities) == 1, "extremal rank law")
    print("rank optimization n=20, r=8: full support {}, one rank {}, two ranks {}"
          .format(sum(sizes), max(sizes), sum(sorted(sizes, reverse=True)[:2])))


def main():
    for p, a, b in [
        (".38880", ".00003644104", ".00003644106"),
        (".390", "-.014681", "-.014679"),
        (".395", "-.075974", "-.075972"),
        (".400", "-.137269", "-.137267"),
    ]:
        strictly_between(frozen_balance(F(p)), a, b, "fixed balance at " + p)
    pair_envelope()
    witness()
    rank_optimization()


if __name__ == "__main__":
    main()
