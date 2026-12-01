#!/usr/bin/env python3
"""Refine native FastTree polytomies before IQ-TREE's fixed-topology branch tests."""
import random
import re
import sys


def refine(newick, seed):
    # FastTree emits plain Newick on the pipeline's normalized identifiers.
    # Keep leaf names, internal labels and branch lengths verbatim.
    rng = random.Random(seed)
    stack = []
    tree = []
    for token in re.findall(r"[(),]|[^(),]+", newick.strip()):
        if token == "(":
            stack.append([[]])
        elif token == ",":
            stack[-1].append([])
        elif token == ")":
            children = stack.pop()
            degree = 2 if stack else 3
            while len(children) > degree:
                pair = []
                for _ in range(2):
                    i = rng.randrange(len(children))
                    children[i], children[-1] = children[-1], children[i]
                    pair.append(children.pop())
                children.append(["(", pair[0], ",", pair[1], "):0"])
            parts = ["("]
            for child in children:
                parts.extend([child, ","])
            parts[-1] = ")"
            (stack[-1][-1] if stack else tree).append(parts)
        else:
            (stack[-1][-1] if stack else tree).append(token)
    if stack:
        raise ValueError("Unbalanced FastTree Newick")
    pending = tree[::-1]
    while pending:
        item = pending.pop()
        if isinstance(item, list):
            pending.extend(reversed(item))
        else:
            yield item


if __name__ == "__main__":
    with open(sys.argv[1]) as source:
        sys.stdout.writelines(refine(source.read(), int(sys.argv[2])))
    print()
