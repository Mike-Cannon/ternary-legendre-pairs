"""Verify all eight printed exponent words and their manuscript count table."""
from pathlib import Path
import re


def main():
    source = Path(__file__).with_name("pairs35-44.tex").read_text(encoding="utf-8")
    entries = re.findall(r"^(\d+) +([AB]) +([012]+)$", source, flags=re.MULTILINE)
    lengths = (35, 38, 41, 44)
    expected = [(n, label) for n in lengths for label in ("A", "B")]
    if [(int(n), label) for n, label, _ in entries] != expected:
        raise ValueError("Expected two labeled words at each length")
    rows = re.findall(r"^(\d+) & 1,\\ldots,(\d+) & \((\d+),(\d+),(\d+)\)", source, re.MULTILINE)
    if [int(row[0]) for row in rows] != list(lengths):
        raise ValueError("Expected a count-table row for each certificate")
    for size, last_shift, *printed in rows:
        n = int(size)
        u = 2 * ((n+1)//3)
        target = [u-2, u, u]
        if int(last_shift) != n-1 or list(map(int, printed)) != target:
            raise ValueError(f"Incorrect count-table row at length {n}")
        words = [list(map(int, digits)) for size, _, digits in entries if int(size) == n]
        if any(len(word) != n for word in words):
            raise ValueError(f"Incorrect word length in the length-{n} pair")
        for shift in range(1, n):
            counts = [0, 0, 0]
            for word in words:
                for j, symbol in enumerate(word):
                    counts[(symbol - word[(j + shift) % n]) % 3] += 1
            if counts != target:
                raise ValueError(f"Length {n}, shift {shift}: {counts}")
        print(f"Length {n}: all {n-1} nonzero shifts have counts {target}")


if __name__ == "__main__":
    main()
