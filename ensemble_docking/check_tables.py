"""Check printed IDH1 score/activity tables in the InsPDE supplement."""
import argparse
import re
from math import isfinite, log10
from pathlib import Path

from scipy.stats import pearsonr, spearmanr

METHODS = ("Glide SP", "PhysDock", "Boltz2", "AF3", "BioEmu2")
LIGANDS = (
    "Zheng compound 3", "Wu compound 16", "Wu compound 22", "SYC-435",
    "IDH125", "IDH146", "HMS-101", "McCoy compound 4", "McCoy compound 1",
)
NUMBER = r"-?\d+\.\d{3}"


def summarize(scores, pic50):
    """Calculate Pearson and Spearman coefficients for a complete ligand panel."""
    if len(scores) != len(pic50) or len(scores) < 2:
        raise ValueError("Expected paired ligand scores and activities")
    if not all(isfinite(x) for x in [*scores, *pic50]):
        raise ValueError("Missing or non-finite score or activity")
    if len(set(scores)) < 2 or len(set(pic50)) < 2:
        raise ValueError("Constant scores or activities")
    return pearsonr(scores, pic50).statistic, spearmanr(scores, pic50).statistic


def negative_mean(glidescores):
    """Input is one eligible, lowest-GlideScore pose per occupied cluster."""
    scores = sorted(glidescores)
    if not scores or not all(map(isfinite, scores)):
        raise ValueError("Expected one or more finite cluster-winner scores")
    best = scores[:5]
    return -sum(best) / len(best)


def unique(pattern, text, label):
    matches = re.findall(pattern, text)
    if len(matches) != 1:
        raise ValueError(f"{label} expected one match, found {len(matches)}. Check SI layout.")
    return matches[0]


def check(s6, s7, s9, *, source_rows=None):
    """Read normalized table text in the published row order. Fail on missing data."""
    pic50 = []
    scores = {method: ([], []) for method in METHODS}
    for ligand in LIGANDS:
        name = re.escape(ligand)
        nm = float(unique(rf"{name} [0-9A-Z]{{4}} (\d+) \[", s6, f"S6 {ligand}"))
        pic50.append(9 - log10(nm))
        start = unique(rf"({name} Glide SP )", s9, f"S9 {ligand}")
        row = s9[s9.index(start) + len(ligand):].lstrip()
        for method in METHODS:
            pattern = (rf"{re.escape(method)} (\d+)/(\d+) ({NUMBER}) / ({NUMBER}) "
                       rf"(Yes|No)/(Yes|No)")
            if method == METHODS[0]:
                pattern += r" (\d+\.\d{2})"
            match = re.match(pattern, row)
            if match is None:
                raise ValueError(f"Cannot read S9 row for {ligand}, {method}")
            if not all(1 <= int(n) <= 200 for n in match.groups()[:2]):
                raise ValueError(f"Invalid S9 eligible count for {ligand}, {method}")
            if method == METHODS[0] and match[7] != f"{pic50[-1]:.2f}":
                raise ValueError(f"S6/S9 activity mismatch for {ligand}")
            for arm in (0, 1):
                score = float(match[3 + arm])
                scores[method][arm].append(score)
                if source_rows is not None:
                    key = method, ligand, ("Static", "InsPDE")[arm]
                    count, mean, recovered, activity = source_rows[key]
                    if (count != int(match[1 + arm]) or abs(mean - score) > 0.00050001
                            or recovered != (match[5 + arm] == "Yes")
                            or abs(activity - pic50[-1]) > 1e-8):
                        raise ValueError(f"Analysis export and S6/S9 differ for {key}")
            row = row[match.end():].lstrip()

    results = {}
    for method, arms in scores.items():
        static, ensemble = (summarize(values, pic50) for values in arms)
        calculated = static[0], ensemble[0], static[1], ensemble[1]
        reported = unique(re.escape(method) + rf" ({NUMBER})" * 4, s7, f"S7 {method}")
        if tuple(f"{x:.3f}" for x in calculated) != reported:
            raise ValueError(f"{method}: calculated {calculated}, S7 reports {reported}")
        results[method] = calculated
    return results


def check_pdf(supplement, *, source_rows=None):
    import pymupdf

    with pymupdf.open(supplement) as doc:
        pages = [" ".join(p.get_text(sort=True).replace("−", "-").split()) for p in doc]
    tables = []
    for number, heading in [(6, "SMILES"), (7, "Score"), (9, "Docking scores")]:
        title = f"Supplementary Table S{number}. "
        matches = [p.partition(title)[2] for p in pages if title + heading in p]
        if len(matches) != 1:
            raise ValueError(f"Cannot identify S{number} in this PDF layout")
        tables.append(matches[0])
    return check(*tables, source_rows=source_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path)
    args = parser.parse_args()
    print("Method        Pearson (Static, InsPDE)    Spearman (Static, InsPDE)")
    for method, values in check_pdf(args.supplement).items():
        print(f"{method:12}" + "".join(f"{x:12.3f}" for x in values))


if __name__ == "__main__":
    main()
