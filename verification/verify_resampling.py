"""Enumerate count records, conditional returns, and a finite rectangle model."""
from collections import Counter, defaultdict
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, gcd


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


def pop(x):
    return bin(x).count("1")


def bernoulli_word(rates):
    out = {0: F(1)}
    for i, p in enumerate(rates):
        ext = {}
        for a, w in out.items():
            if p < 1:
                ext[a] = w * (1 - p)
            if p > 0:
                ext[a | (1 << i)] = w * p
        out = ext
    return out


def mixture(laws):
    out = Counter()
    for w, law in laws:
        for a, v in law.items():
            out[a] += w * v
    return {a: p for a, p in out.items() if p}


def sawin_geometric(n, q, theta):
    def moment(t):
        return (1 - theta) * q ** t / (1 - theta * q ** t)

    law = {}
    for a in range(1 << n):
        t = pop(a)
        law[a] = sum((-1) ** j * comb(t, j) * moment(n - t + j) for j in range(t + 1))
    return law


def integer_weights(law):
    den = 1
    for p in law.values():
        den = den * p.denominator // gcd(den, p.denominator)
    return {a: int(p * den) for a, p in law.items()}


def receipt(rows, n, retained):
    cols = [sum((a >> i) & 1 for a in rows) for i in range(n)]
    return tuple(c if (retained >> i) & 1 else int(c > 0) for i, c in enumerate(cols))


def pool(law, n, k, j, mask):
    weights = integer_weights(law)
    total = sum(weights.values()) ** k
    cells = defaultdict(Counter)
    for rows in combinations_with_replacement(sorted(weights), k):
        mult = Counter(rows)
        orderings = factorial(k)
        row_weight = 1
        for a, m in mult.items():
            orderings //= factorial(m)
            row_weight *= weights[a] ** m
        mass = orderings * row_weight
        cell = cells[receipt(rows, n, mask)]
        for a, m in mult.items():
            cell[a] += mass * m
    result = Counter()
    recovered = Counter()
    for record, counts in cells.items():
        amount = sum(counts.values())
        for a, num in counts.items():
            recovered[a] += num
        for i in range(n):
            if mask & (1 << i):
                ones = sum(num for a, num in counts.items() if a & (1 << i))
                check(k * ones == amount * record[i], "conditional bit given a count")
        unions = {0: 1}
        for _ in range(j):
            nxt = Counter()
            for a, x in unions.items():
                for b, y in counts.items():
                    nxt[a | b] += x * y
            unions = nxt
        for a, num in unions.items():
            result[a] += F(num, k * total * amount ** (j - 1))
        if (k, j, mask) == (2, 2, (1 << n) - 1):
            arm = {a: F(num, amount) for a, num in counts.items()}
            returned = {a: F(num, amount ** j) for a, num in unions.items()}
            before = total_correlation(arm, n)
            after = total_correlation(returned, n)
            check(after[1] <= j * before[0], "conditional data-processing comparison")
    check(sum(result.values()) == 1 and all(p > 0 for p in result.values()),
          "normalization")
    check({a: F(x, k * total) for a, x in recovered.items()} == law,
          "first returned arm changed its law")
    if mask == (1 << n) - 1:
        residual = Counter()
        joint = {}
        for c, counts in cells.items():
            for a, num in counts.items():
                rest = tuple(v - ((a >> i) & 1) for i, v in enumerate(c))
                residual[rest] += num
                joint[rest, a] = num
        check(all(num == residual[rest] * law[a] for (rest, a), num in joint.items()),
              "row and remaining count are dependent")
    return result


def omission(q, k, j):
    return sum(comb(k, t) * q ** t * (1 - q) ** (k - t) * F(t, k) ** j
               for t in range(k + 1))


def project(law, mask):
    out = Counter()
    for a, p in law.items():
        out[a & mask] += p
    return out


def symbolic_balance(law, output, mask, marginals):
    # Collect formal coefficients of log(r) for positive rational r.
    # log |F_v| is expanded as log |F| + log P_X(v). The common constant cancels.
    x, y = project(law, mask), project(output, mask)
    terms = Counter()

    def entropy(pmf, weight):
        for p in pmf:
            if p:
                terms[p] -= weight * p

    def tc(pmf, weight):
        for i in range(mask.bit_length()):
            if mask & (1 << i):
                entropy(project(pmf, 1 << i).values(), weight)
        entropy(pmf.values(), -weight)

    for i, (qx, qu) in enumerate(marginals):
        if mask & (1 << i):
            entropy((qu, 1 - qu), 1)
            entropy((qx, 1 - qx), -1)
    tc(y, -1)
    tc(x, 1)
    for a in x:
        terms[x[a]] -= x[a] - y[a]
    for a in y:
        terms[y[a]] += y[a]
        terms[x[a]] -= y[a]
    terms.pop(F(1), None)
    check(all(v == 0 for v in terms.values()), "signed identity failed")


def entropy_interval(law):
    low = Context(prec=48, rounding=ROUND_FLOOR)
    up = Context(prec=48, rounding=ROUND_CEILING)
    near = Context(prec=48, rounding=ROUND_HALF_EVEN)
    lo = hi = Decimal(0)
    for p in law.values():
        if p == 0 or p == 1:
            continue
        a, b = Decimal(p.numerator), Decimal(p.denominator)
        l, u = low.divide(a, b), up.divide(a, b)
        min_cost = max(Decimal(0), near.next_plus(near.ln(u)).copy_negate())
        max_cost = near.next_minus(near.ln(l)).copy_negate()
        lo = low.add(lo, low.multiply(l, min_cost))
        hi = up.add(hi, up.multiply(u, max_cost))
    return F(lo), F(hi)


def total_correlation(law, n):
    marginals = [sum(p for a, p in law.items() if a & (1 << i)) for i in range(n)]
    if law == bernoulli_word(marginals):
        return F(0), F(0)
    bits = [entropy_interval({0: 1-p, 1: p}) for p in marginals]
    joint_lo, joint_hi = entropy_interval(law)
    return sum(lo for lo, _ in bits) - joint_hi, sum(hi for _, hi in bits) - joint_lo


def test_law(name, law, n, rates=None):
    check(all(v > 0 for v in law.values()) and sum(law.values()) == 1, "invalid law")
    mask = (1 << n) - 1
    is_uc = all((a | b) in law for a, b in combinations(law, 2))
    uniform = len(set(law.values())) == 1
    configs = [(2, 2, mask), (3, 2, mask), (4, 3, mask), (3, 2, mask >> 1), (2, 3, 0)]
    for k, j, retained in configs:
        y = pool(law, n, k, j, retained)
        marginals = []
        for i in range(n):
            q = sum(p for a, p in law.items() if not a & (1 << i))
            measured = sum(p for a, p in y.items() if not a & (1 << i))
            moment = omission(q, k, j)
            if retained & (1 << i):
                check(measured == moment, "count-channel marginal")
            elif rates is not None:
                moment = q ** k
                if moment != 1:
                    moment += (1 - q ** k) * ((q - q ** k) / (1 - q ** k)) ** j
                check(measured == moment, "exterior union-channel marginal")
            marginals.append((q, moment))
        if rates is not None:
            check(y == bernoulli_word([1 - v for _, v in marginals]), "product factorization")
        if is_uc:
            check(set(y) <= set(law), "escape from an exact family")
            if uniform:
                symbolic_balance(law, y, retained, marginals)
                if y != law:
                    check(entropy_interval(y)[1] < entropy_interval(law)[0],
                          "entropy did not decrease on a nonuniform exact-family output")
        if (k, j, retained) == configs[0]:
            xl, xu = entropy_interval(law)
            yl, yu = entropy_interval(y)
            gain_lo, gain_hi = yl - xu, yu - xl
            # Print outward integer bounds in millionths of a nat.
            lower = (10 ** 6 * gain_lo).__floor__()
            upper = (10 ** 6 * gain_hi).__ceil__()
            print("{}: 2-parent 2-return gain in [{},{}] micro-nats".format(name, lower, upper))


def rectangle(data, labels, n, m):
    return sum(1 << (m * i + t) for i in range(n) for t in range(m)
               if data & (1 << i) or labels & (1 << t))


def toy_rectangles():
    # Enumerate every multiset, including those containing an upper-layer word.
    n, m, r, cutoff = 3, 4, 1, 2
    low = {rectangle(a, 1 << t, n, m): (a, t) for a in range(1 << n)
           if pop(a) == r for t in range(m)}
    high = {rectangle(a, s, n, m) for a in range(1 << n) if pop(a) >= cutoff
            for s in range(1 << m)}
    rows = set(low) | high
    mask = (1 << (n * m)) - 1
    for k in (2, 3):
        cells = Counter()
        distinct_labels = {}
        for word in combinations_with_replacement(sorted(rows), k):
            rec = receipt(word, n * m, mask)
            cells[rec] += 1
            if all(x in low for x in word) and len({low[x][1] for x in word}) == k:
                distinct_labels[rec] = word
        check(len(distinct_labels) == comb(m, k) * comb(n, r) ** k, "distinct records")
        for rec, word in distinct_labels.items():
            check(cells[rec] == 1, "other multiset gives the same record")
            mins = [min(rec[m*i:m*(i+1)]) for i in range(n)]
            decoded = []
            for t in range(m):
                holes = sum(1 << i for i in range(n) if rec[m*i+t] > mins[i])
                if holes:
                    decoded.append(rectangle(((1 << n) - 1) ^ holes, 1 << t, n, m))
            check(sorted(decoded) == list(word), "failed explicit decoder")
        print("toy rectangle k={}: {} unique good full records".format(k, len(distinct_labels)))
    hull = set(rows)
    while True:
        extra = {a | b for a, b in combinations(hull, 2)} - hull
        if not extra:
            break
        hull.update(extra)
    predicted = {rectangle(a, s, n, m) for a in range(1 << n) for s in range(1 << m)
                 if (s and pop(a) >= r) or pop(a) >= cutoff}
    check(hull == predicted and hull != rows, "exact union closure")


def masked_toy():
    n, m, width, k = 3, 5, 2, 2
    full = (1 << (n*m)) - 1
    low = {rectangle(a, s, n, m): (a, s) for a in (1, 2, 4)
           for s in range(1 << m) if pop(s) == width}
    rows = set(low) | {rectangle(a, s, n, m) for a in (3, 5, 6, 7)
                       for s in range(1 << m)}
    masks = [full, full ^ sum(1 << (m*i+i) for i in range(n)),
             full ^ 21, full ^ (21 << m), 0]
    total_unique = total_common = insufficient = 0
    for mask in masks:
        kept = [{t for t in range(m) if mask & (1 << (m*i+t))} for i in range(n)]
        cells = Counter()
        for word in combinations_with_replacement(sorted(rows), k):
            cells[receipt(word, n*m, mask)] += 1
        for x, y in combinations(low, 2):
            a, s = low[x]
            b, t = low[y]
            if s & t or a == b:
                continue
            rec = receipt((x, y), n*m, mask)
            sufficient = (
                all(any(not ((s | t) >> u & 1) for u in c) for c in kept)
                and all(any(u in kept[i] and not (v >> i & 1) for i in range(n))
                        for v, tags in ((a, s), (b, t)) for u in range(m) if tags >> u & 1)
                and all(any((a ^ b) >> i & 1 and {u, v} <= kept[i] for i in range(n))
                        for u in range(m) if s >> u & 1 for v in range(m) if t >> v & 1)
                and all(any((tags >> u) & 1 for u in c) for tags in (s, t) for c in kept)
            )
            if sufficient:
                check(cells[rec] == 1, "masked decoding conditions missed an alternative")
                total_unique += 1
            if mask == 0 and cells[rec] > 1:
                insufficient += 1
        traces = Counter(x & mask for x in rows)
        for x, (a, s) in low.items():
            observed_zero = mask & ~x
            if (all(any(observed_zero & (1 << (m*i+t)) for t in range(m))
                    for i in range(n) if not (a >> i & 1))
                    and all(any(observed_zero & (1 << (m*i+t)) for i in range(n))
                            for t in range(m) if not (s >> t & 1))):
                check(traces[x & mask] == 1, "trace certificate missed an alternative")
                total_common += 1
    check(min(total_unique, total_common, insufficient) > 0, "vacuous mask test")
    hull = set(rows)
    while True:
        extension = {x | y for x, y in combinations(hull, 2)} - hull
        if not extension:
            break
        hull.update(extension)
    predicted = {rectangle(a, s, n, m) for a in range(1 << n) for s in range(1 << m)
                 if (pop(a) >= 1 and pop(s) >= width) or pop(a) >= 2}
    check(predicted == hull, "closure with two tags")
    print("masked toy: {} decoded pairs, {} unique single traces, {} ambiguous empty-mask pairs"
          .format(total_unique, total_common, insufficient))


def overlap_and_product_checks():
    for n, r in ((6, 2), (7, 3), (8, 3)):
        layer = [a for a in range(1 << n) if pop(a) == r]
        for b in range(r, min(n, 2*r) + 1):
            edges = [(x, y) for x in layer for y in layer if pop(x | y) == b]
            degree = comb(r, 2*r-b) * comb(n-r, b-r)
            for side in (0, 1):
                check(Counter(e[side] for e in edges) == {x: degree for x in layer},
                      "fixed-overlap marginal")
            counts = Counter(x | y for x, y in edges)
            check(len(counts) == comb(n, b) and len(set(counts.values())) == 1,
                  "fixed-overlap output")
    for p in (F(".39"), F(".40"), F(".42"), F(".45")):
        q = 1 - p
        best = (q + q*q) / 2
        positive = p in (F(".39"), F(".40"), F(".42"))
        check(best < F(1, 2) and (best > p) == (q * q + 3 * q - 2 > 0)
              and (best > p) == positive, "product crossing")
        check(all(omission(q, k, j) <= best for k in range(2, 17) for j in range(2, 13)),
              "convex-order product extremum")


def uniform_union_coupling():
    # Pick a possible union uniformly, then an ordered pair of low parents
    # giving that union uniformly. Check both marginals by direct counting.
    for n, r, m, s in ((5, 2, 4, 1), (6, 2, 5, 2)):
        rows = [rectangle(a, b, n, m) for a in range(1 << n) if pop(a) == r
                for b in range(1 << m) if pop(b) == s]
        decompositions = Counter(x | y for x in rows for y in rows)
        size = (sum(comb(n, t) for t in range(r, 2*r + 1))
                * sum(comb(m, t) for t in range(s, 2*s + 1)))
        check(len(decompositions) == size, "two-parent support size")
        weights = {z: F(1, size * count) for z, count in decompositions.items()}
        left, right, unions = Counter(), Counter(), Counter()
        for x in rows:
            for y in rows:
                z = x | y
                left[x] += weights[z]
                right[y] += weights[z]
                unions[z] += weights[z]
        target = {x: F(1, len(rows)) for x in rows}
        check(left == target and right == target and set(unions.values()) == {F(1, size)},
              "uniform union did not preserve the input marginals")
        print("unrestricted low-layer optimum: {} inputs, {} equally likely unions"
              .format(len(rows), size))


def main():
    for p in (F(0), F(1), F(".381966"), F(".39"), F(".4"), F(".42"), F(".45"), F(".5")):
        rates = [p] * 3
        test_law("product " + str(p), bernoulli_word(rates), 3, rates)
    rates = [F(1, 5), F(2, 5), F(1, 2)]
    test_law("heterogeneous product", bernoulli_word(rates), 3, rates)
    for name, q in (("Sawin two components", F(".618034")),
                    ("Moffat two-point proxy", F(".707107"))):
        live = F(".605") / q
        law = mixture([(live, bernoulli_word([1-q] * 3)), (1-live, {7: F(1)})])
        test_law(name, law, 3)
    test_law("Sawin geometric", sawin_geometric(3, F(".61"), F(1, 50)), 3)
    mixed = mixture([(F(1, 2), bernoulli_word([F(1, 4), F(1, 2), F(2, 5)])),
                     (F(1, 2), bernoulli_word([F(1, 2), F(1, 4), F(2, 5)]))])
    test_law("crossed product mixture", mixed, 3)
    for name, n, support in [
        ("two-set block", 6, (0, 63)), ("three-set chain", 6, (0, 7, 63)),
        ("four-set block square", 6, (0, 7, 56, 63)),
        ("noncube VC two", 3, (0, 1, 2, 3, 5, 6, 7)),
        ("dense half cube", 3, (0, 1, 3, 7)),
        ("cube missing top", 3, tuple(range(7))),
        ("small bilayer", 5, (1, 2, 4, 8, 16, 15, 23, 27, 29, 30, 31)),
    ]:
        test_law(name, {a: F(1, len(support)) for a in support}, n)
    toy_rectangles()
    masked_toy()
    overlap_and_product_checks()
    uniform_union_coupling()


if __name__ == "__main__":
    main()
