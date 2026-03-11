#!/usr/bin/env python3

from itertools import combinations
import sys


def generate_pairs(input_list):
    pairs = []
    for a, b in combinations(input_list, 2):
        if a <= b:
            pairs.append((a, b))
        else:
            pairs.append((b, a))
    return pairs


def main():
    input_list = sys.argv[1]

    with open(input_list, "r") as fh:
        input_list = [line.strip() for line in fh if line.strip()]

    pairs = generate_pairs(input_list)

    for pair in pairs:
        print(f"{pair[0]}\t{pair[1]}")


if __name__ == "__main__":
    main()
