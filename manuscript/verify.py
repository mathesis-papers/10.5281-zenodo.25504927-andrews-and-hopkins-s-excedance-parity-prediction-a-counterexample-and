"""Check excedance and joint partition statistics by two exact methods."""

from collections import Counter


def coefficients(n):
    counts = {}
    excedances = 0
    while excedances * (excedances + 1) <= n:
        degree = n - excedances * (excedances + 1)
        series = [1] + [0] * degree
        for bound in (excedances, excedances + 1):
            for part in range(1, bound + 1):
                for weight in range(part, degree + 1):
                    series[weight] += series[weight - part]
        counts[excedances] = series[degree]
        excedances += 1
    return counts


def partitions(remaining, cap):
    if remaining == 0:
        yield ()
    else:
        for first in range(min(remaining, cap), 0, -1):
            for tail in partitions(remaining - first, first):
                yield (first,) + tail


def joint_coefficients(n):
    counts = Counter()
    if n == 0:
        counts[0, 0, 0] = 1
    for durfee in range(1, n + 1):
        degree = n - durfee * durfee
        if degree < 0:
            break
        right = [1] + [0] * degree
        for part in range(1, durfee):
            for weight in range(part, degree + 1):
                right[weight] += right[weight - part]
        lower = Counter({(0, 0): 1})
        for part in range(1, durfee + 1):
            for weight in range(part, degree + 1):
                for length in range(1, weight + 1):
                    lower[weight, length] += lower[weight - part, length - 1]
        for right_weight in range(degree + 1):
            for copies in range((degree - right_weight) // durfee + 1):
                lower_weight = degree - right_weight - copies * durfee
                for length in range(lower_weight + 1):
                    term = right[right_weight] * lower[lower_weight, length]
                    if term:
                        counts[durfee, durfee - 1 + int(copies > 0), length] += term
    return counts


def direct_joint(n):
    counts = Counter()
    self_conjugate = Counter()
    signed_groups = Counter()
    symmetric_groups = Counter()
    for partition in partitions(n, n):
        durfee = sum(part >= index for index, part in enumerate(partition, 1))
        excedances = sum(part > index for index, part in enumerate(partition, 1))
        deficiencies = sum(part < index for index, part in enumerate(partition, 1))
        counts[durfee, excedances, deficiencies] += 1
        width = partition[0] if partition else 0
        conjugate = tuple(sum(part >= col for part in partition) for col in range(1, width + 1))
        outside = partition[durfee:] + conjugate[durfee:]
        key = durfee, tuple(outside.count(j) for j in range(1, durfee + 1))
        signed_groups[key] += (-1) ** deficiencies
        if conjugate == partition:
            self_conjugate[durfee] += 1
            symmetric_groups[key] += 1
    for key, signed in signed_groups.items():
        expected = int(all(m % 2 == 0 for m in key[1]))
        if signed != expected or symmetric_groups[key] != expected:
            raise ValueError(f"Multiplicity identity fails at n={n}, group={key}")
    return counts, self_conjugate


def main():
    differences = []
    for n in range(29):
        listed = Counter(
            sum(part > index for index, part in enumerate(partition, 1))
            for partition in partitions(n, n)
        )
        counts = coefficients(n)
        if counts != dict(listed):
            raise ValueError(f"Excedance counts disagree at n={n}")
        even = sum(value for k, value in counts.items() if k % 2 == 0)
        odd = sum(value for k, value in counts.items() if k % 2 == 1)
        differences.append(even - odd)
        if n >= 12:
            print(f"n={n:2} even={even:4} odd={odd:4} difference={even - odd:4}")
    if counts != {0: 1, 1: 196, 2: 1690, 3: 1672, 4: 159}:
        raise ValueError("Unexpected counts at n=28")
    if any(value <= 0 for value in differences[12:28]) or differences[28] != -18:
        raise ValueError("Unexpected initial sign pattern")
    print("Counts by k at n=28:", ", ".join(str(value) for value in counts.values()))
    print("Both finite calculations agree for every k at each 0 <= n <= 28.")
    for n in range(29):
        joint = joint_coefficients(n)
        listed, self_conjugate = direct_joint(n)
        if joint != listed:
            raise ValueError(f"Joint counts disagree at n={n}")
        signed = Counter()
        for (durfee, excedances, deficiencies), count in joint.items():
            signed[durfee] += (-1) ** deficiencies * count
        if any(signed[d] != self_conjugate[d] for d in range(n + 1)):
            raise ValueError(f"Signed counts disagree at n={n}")
    print("Joint counts agree for every Durfee size, excedance and deficiency count at each 0 <= n <= 28.")
    print("The signed deficiency count equals the self-conjugate count at every Durfee size for 0 <= n <= 28.")
    print("For every combined multiplicity vector through 28, both counts are 1 if all entries are even and 0 otherwise.")


if __name__ == "__main__":
    main()
