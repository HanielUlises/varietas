#!/usr/bin/env python3
"""Writes numbers.tex, the measured numbers main.tex quotes, from the files
export.cpp writes. Run from anywhere; reads this directory, writes beside
main.tex. Every number in the paper's text and tables that is not quoted from
the IKFast comparison comes through here."""

import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "numbers.tex")

ARMS = {"general": "Gen", "ur": "UR", "industrial": "Ind", "skewed": "Skew"}
FIELDS = ["configurations", "complete", "exact", "build", "rmed", "rpnn", "rmissed",
          "rnone", "rworst", "regposes", "regmed", "regmissed", "regworst",
          "singposes", "singmed", "singnone", "singworst", "backup", "nudged",
          "regnudged"]


def rows(name):
    with open(os.path.join(HERE, name)) as f:
        return [line.split() for line in f if line.strip() and not line.startswith("#")]


def sci(text):
    """1.6e-11 as 1.6\\times10^{-11}, for math mode."""
    mantissa, exponent = text.lower().split("e")
    mantissa = mantissa.rstrip("0").rstrip(".") if "." in mantissa else mantissa
    return f"{mantissa}\\times10^{{{int(exponent)}}}"


def whole(text):
    return str(int(round(float(text))))


def main():
    out = ["% Written by data/numbers.py from the files data/export.cpp wrote. Do not edit."]

    def define(name, value):
        out.append(f"\\newcommand{{\\{name}}}{{{value}}}")

    for row in rows("arms.dat"):
        key = ARMS[row[0]]
        values = dict(zip(FIELDS, row[1:]))
        for field in ["configurations", "complete", "exact", "rmissed", "rnone", "regposes",
                      "regmissed", "singposes", "singnone", "backup", "nudged", "regnudged"]:
            define(key + field.capitalize(), values[field])
        define(key + "Build", f"{float(values['build']):.1f}")
        for field in ["rmed", "rpnn", "regmed", "singmed"]:
            define(key + field.capitalize(), whole(values[field]))
        for field in ["rworst", "regworst", "singworst"]:
            define(key + field.capitalize(), sci(values[field]))

    for row in rows("accuracy.dat"):
        key = ARMS[row[0]]
        define(key + "AccCount", row[1])
        define(key + "AccElimMed", sci(row[2]))
        define(key + "AccElimPnn", sci(row[3]))
        define(key + "AccElimWorst", sci(row[4]))
        define(key + "AccNewtonMed", sci(row[5]))
        define(key + "AccNewtonWorst", sci(row[6]))

    for row in rows("held.dat"):
        key = "Held" + "ABCDEFG"[int(row[0]) - 1]
        define(key + "Build", f"{float(row[1]):.1f}")
        define(key + "Med", whole(row[2]))
        define(key + "Pnn", whole(row[3]))
        define(key + "Poses", row[4])
        define(key + "Missed", row[5])
        define(key + "Worst", sci(row[6]))

    for row in rows("prismatic.dat"):
        key = {"stanford": "Stan", "general_slide": "Slide"}[row[0]]
        define(key + "Configurations", row[1])
        define(key + "Build", f"{float(row[2]):.1f}")
        define(key + "Med", whole(row[3]))
        define(key + "Pnn", whole(row[4]))
        define(key + "Poses", row[5])
        define(key + "Missed", row[6])
        define(key + "Worst", sci(row[7]))

    qz, ordinary = rows("eigen.dat")[0]
    define("QZTime", whole(qz))
    define("EigTime", whole(ordinary))

    # How many random poses returned each count, for the text.
    for arm, key in ARMS.items():
        counts = {int(c): int(n) for c, n in rows(f"counts_{arm}.dat")}
        total = sum(counts.values())
        define(key + "Poses", str(total))
        define(key + "Mean", f"{sum(c * n for c, n in counts.items()) / total:.2f}")
        define(key + "Most", str(max(c for c, n in counts.items() if n > 0)))

    # The Stanford arm's miss, described only while the measurement shows it.
    stanford = [r for r in rows("prismatic.dat") if r[0] == "stanford"][0]
    missed = int(stanford[6])
    if missed == 0:
        define("StanfordMissText", "")
    else:
        define("StanfordMissText", (
            f"On the Stanford arm the configuration that made the pose was missed at {missed} "
            f"pose{'s' if missed > 1 else ''} of {stanford[5]} (Table~\\ref{{tab:extensions}}). "
            "At the pose examined, two real roots of $\\det\\Sigma$ lay between $10^{-5}$ and "
            "$10^{-4}$ apart, relative, just outside the tolerance within which roots are taken to "
            "coincide. Each was then treated as simple, its kernel vector mixed the two "
            "configurations, Newton's steps from it did not reach the pose, and both were "
            "rejected; the cut has sixteen roots for eight configurations, so rejected roots are "
            "expected and did not mark the pose for the nudged solve. With the tolerance at "
            "$10^{-4}$ all eight configurations return, within $10^{-11}$, and treating a "
            "rejected root with a near neighbour as coinciding would send such a pose to the "
            "nudged solve."))

    with open(OUT, "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
