"""Exact finite checks for the transversal and positive-activity arguments."""
from fractions import Fraction as F
from itertools import combinations, product


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


def bits(x):
    return bin(x).count("1")


def submasks(mask):
    x = mask
    while x:
        yield x
        x = (x - 1) & mask
    yield 0


def closed(family):
    return all((a | b) in family for a, b in combinations(family, 2))


def all_closed(n):
    # When a mask is visited in descending order, all its proper supersets
    # have already been decided, including every necessary join with an old row.
    current = set()

    def extend(a):
        if a < 0:
            if any(current):
                yield frozenset(current)
            return
        yield from extend(a - 1)
        if all((a | b) in current for b in current):
            current.add(a)
            yield from extend(a - 1)
            current.remove(a)

    yield from extend((1 << n) - 1)


def generated(gens, bottom):
    members = {0}
    for a in gens:
        members.update([a | b for b in members])
    if not bottom:
        members.discard(0)
    return frozenset(members)


def targeted(n):
    top = (1 << n) - 1
    families = {frozenset(range(1 << n)), frozenset(range(1 << (n - 1)))}
    for rank in (2, 3, 4):
        layer = [a for a in range(1, top + 1) if bits(a) == rank]
        for count in (1, 2, 3):
            for generators in combinations(layer, count):
                for bottom in (False, True):
                    families.add(generated(generators, bottom))
    for threshold in range(1, n + 1):
        tail = frozenset(a for a in range(top + 1) if bits(a) >= threshold)
        families.update((tail, tail | {0}))
    # Every family with this active ground set contains its top.
    # This covers all labelled examples with up to four members.
    for extra in range(4):
        for lower in combinations(range(top), extra):
            candidate = frozenset(lower + (top,))
            if closed(candidate):
                families.add(candidate)
    # Dense Karpas regime, including density exactly 1/2. Deleting a
    # coatom from a cube usually breaks closure; deleting atoms preserves it.
    atoms = {1 << i for i in range(n)}
    for missing in submasks(top):
        families.add(frozenset(a for a in range(top + 1)
                               if a not in atoms or not (a & missing)))
    check(not closed(set(range(top))), "cube minus its top must be rejected")
    return families


def vc_dimension(family, universe):
    return max(bits(t) for t in submasks(universe)
               if len({a & t for a in family}) == (1 << bits(t)))


def is_small_block_cube(family):
    if 0 not in family:
        return False
    if len(family) == 2:
        return True
    if len(family) != 4:
        return False
    a, b = sorted(family - {0, max(family)})
    return a & b == 0 and a | b == max(family)


def verify_family(family):
    check(closed(family) and any(family), "invalid UC input")
    top, size = max(family), len(family)
    if size == 1:
        return 0, False
    d = vc_dimension(family, top)
    counts = {1 << i: sum(bool(a & (1 << i)) for a in family)
              for i in range(top.bit_length()) if top & (1 << i)}
    maxim = max(counts.values())
    if size >= 1 << (bits(top) - 1):
        check(2 * maxim >= size, "dense-family control")
    minima = [a for a in family if all(a == b or (a & b) != b for b in family)]
    for base in minima:
        allowed = top ^ base
        hits = {t for t in submasks(allowed)
                if all(a == base or a & t for a in family)}
        check(allowed in hits, "outside a minimal member")
        for t in hits:
            if any((t ^ bit) in hits for bit in counts if t & bit):
                continue
            k = bits(t)
            check(1 <= k <= d, "shattered transversal cardinality")
            check({a & t for a in family} == set(submasks(t)), "missing trace")
            check(sum((a & t) == 0 for a in family) == 1, "empty trace multiplicity")
            total = sum(value for bit, value in counts.items() if bit & t)
            check(total >= size + (k - 2) * (1 << (k - 1)), "trace surplus")
            if k <= 2:
                check(2 * maxim >= size and (2 * maxim == size) == is_small_block_cube(family),
                      "two-point transversal criterion in arbitrary VC dimension")
    if d <= 2:
        check(2 * maxim >= size, "VC-two abundance")
        check((2 * maxim == size) == is_small_block_cube(family), "equality cases")
        if 0 not in family:
            check(2 * maxim > size, "strict empty-set-free abundance")
    return d, 2 * maxim == size


def three_arms(length):
    tag_mask = 7
    external = ((1 << (3 * length)) - 1) << 3
    rows = {0, tag_mask | external}
    for a, b in combinations((1, 2, 4), 2):
        rows.add(external | a | b)
    for i in range(3):
        shift = 3 + length * i
        block = ((1 << length) - 1) << shift
        for s in range(length + 1):
            rows.add((1 << i) | (external ^ block) | (((1 << s) - 1) << shift))
    check(closed(rows) and len(rows) == 3 * length + 8, "three-arm construction")
    counts = [sum(bool(a & bit) for a in rows) for bit in (1, 2, 4)]
    check(counts == [length + 4] * 3 and 2 * max(
        sum(bool(a & (1 << i)) for a in rows) for i in range(3, 3 + 3 * length)
    ) > len(rows), "three-arm abundances")
    if length == 1:
        check(vc_dimension(rows, max(rows)) == 3, "three-arm VC dimension")


def explicit_lift(base, n, copies, width, z):
    # Small independent enumeration of the power, cloning and coatom formulas.
    all_coords = n * copies * width
    top = (1 << all_coords) - 1
    rows = set()
    for word in product(base, repeat=copies):
        row = 0
        for b, a in enumerate(word):
            for i in range(n):
                if a & (1 << i):
                    row |= ((1 << width) - 1) << ((b * n + i) * width)
        rows.add(row)
    rows.update(top ^ (1 << i) for i in range(all_coords))
    check(closed(rows), "lift broke closure")
    incidences = {tuple(sorted(a for a in rows if a & (1 << i)))
                  for i in range(all_coords)}
    check(len(incidences) == all_coords, "lift did not separate twins")
    check(len(rows) == len(base) ** copies + all_coords, "lift count")
    weights = {a: z ** bits(a) for a in rows}
    total = sum(weights.values())
    block = sum(z ** (width * bits(a)) for a in base)
    high = z ** (all_coords - 1)
    check(total == block ** copies + all_coords * high, "lift partition sum")
    for i in range(all_coords):
        bit = 1 << ((i // width) % n)
        numerator = sum(z ** (width * bits(a)) for a in base if a & bit)
        actual = sum(w for a, w in weights.items() if a & (1 << i))
        check(actual == block ** (copies - 1) * numerator + (all_coords - 1) * high,
              "lift coordinate numerator")


def tilt_checks():
    for base in all_closed(2):
        if max(base) != 3 or len(base) < 2:
            continue
        for z in (F(3, 4), F(1), F(5, 4)):
            explicit_lift(base, 2, 2, 2, z)
    copies, width = 32, 1000
    d = copies * width
    p0 = F((1 << (copies - 1)) + d - 1, (1 << copies) + d)
    q = F(101, 100) ** width
    check(F(1, 2) < p0 < F(".50001"), "uniform tilt witness")
    check(min(q / (1 + q), F(d - 1, d)) > F(".9999"), "tilted witness")
    print("separating tilt witness: 32000 coordinates; p(1)<.50001, p(101/100)>.9999")


def main():
    for n in range(1, 7):
        families = all_closed(n) if n <= 4 else targeted(n)
        count = low = empty_free = equality = 0
        for family in families:
            d, tight = verify_family(family)
            count += 1
            low += d <= 2
            empty_free += d <= 2 and 0 not in family
            equality += d <= 2 and tight
        print("n={} {} families={}, VC<=2={}, empty-free={}, equality={}".format(
            n, "exhaustive" if n <= 4 else "selected", count, low, empty_free, equality))
    for length in (1, 2, 4, 6, 12, 25):
        three_arms(length)
    check(F(29, 83) < F(2, 5), "three-arm local obstruction")
    tilt_checks()


if __name__ == "__main__":
    main()
