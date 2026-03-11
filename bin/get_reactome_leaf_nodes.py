#!/usr/bin/env python3

import pandas as pd
import sys


def main():
    in_tsv = sys.argv[1]

    df = pd.read_csv(in_tsv, sep="\t", header=None, names=["parent", "child"])

    leaves = set(df.child) - set(df.parent)

    for leaf in list(leaves):
        print(leaf)


if __name__ == "__main__":
    main()
