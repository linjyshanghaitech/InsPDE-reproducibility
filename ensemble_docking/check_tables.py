"""Check printed IDH1 score/activity tables in the InsPDE supplement."""
import argparse
import re
from math import isfinite, log10
from pathlib import Path

from scipy.stats import pearsonr, spearmanr

from .pocket8 import ARMS, COMPOUNDS, LIGANDS, METHODS, read_csv, table_rows

NUMBER = r"-?\d+\.\d{3}"


def summarize(scores, pic50):
    """Calculate Pearson and Spearman coefficients for the eligible ligands in one condition."""
    if len(scores) != len(pic50) or len(scores) < 2:
        raise ValueError("Expected paired ligand scores and activities")
    if not all(isfinite(x) for x in [*scores, *pic50]):
        raise ValueError("Missing or non-finite score or activity")
    if len(set(scores)) < 2 or len(set(pic50)) < 2:
        raise ValueError("Constant scores or activities")
    return pearsonr(scores, pic50).statistic, spearmanr(scores, pic50).statistic


def unique(pattern, text, label):
    matches = re.findall(pattern, text)
    if len(matches) != 1:
        raise ValueError(f"{label} expected one match, found {len(matches)}. Check SI layout.")
    return matches[0]


def correlations(records):
    """Calculate Table S7 separately for each method and condition."""
    results = {}
    for method in METHODS:
        panels = []
        for arm in ARMS.values():
            points = [records[method, name, arm] for name in LIGANDS]
            pairs = [(score, activity) for n, score, _, activity in points if n]
            panels.append((len(pairs), *summarize(*zip(*pairs))))
        results[method] = tuple(x for pair in zip(*panels) for x in pair)
    return results


def check(s6, s7, s9, *, source_rows=None):
    """Validate printed scores and missing cells before using unrounded values."""
    records = table_rows() if source_rows is None else source_rows
    # Earlier supplements printed negative GlideScore without a Region column.
    regions = {}
    if "Ligand Region Method" in s9:
        regions = {COMPOUNDS[r["compound"]]: r["region"]
                   for r in read_csv(Path(__file__).with_name("ligands.csv"))}
    for ligand in LIGANDS:
        name = re.escape(ligand)
        nm = float(unique(rf"{name} [0-9A-Z]{{4}} (\d+)\b", s6, f"S6 {ligand}"))
        activity = 9 - log10(nm)
        prefix = f"{ligand} {regions[ligand]}" if regions else ligand
        start = unique(rf"({re.escape(prefix)} Glide SP )", s9, f"S9 {ligand}")
        row = s9[s9.index(start) + len(prefix):].lstrip()
        for method in METHODS:
            pattern = (rf"{re.escape(method)} (\d+)/(\d+) ({NUMBER}|NA) / ({NUMBER}|NA) "
                       rf"(Yes|No|NA)/(Yes|No|NA)")
            if method == METHODS[0]:
                pattern += r" (\d+\.\d{2})"
            match = re.match(pattern, row)
            if match is None:
                raise ValueError(f"Cannot read S9 row for {ligand}, {method}")
            if method == METHODS[0] and match[7] != f"{activity:.2f}":
                raise ValueError(f"S6/S9 activity mismatch for {ligand}")
            for i, arm in enumerate(ARMS.values()):
                key = method, ligand, arm
                n, score, recovered, value = records[key]
                if regions and n:
                    score = -score
                expected = (str(n), f"{score:.3f}" if n else "NA",
                            ("Yes" if recovered else "No") if n else "NA")
                if (expected != (match[1+i], match[3+i], match[5+i])
                        or abs(value - activity) > 1e-8):
                    raise ValueError(f"Analysis export and S6/S9 differ for {key}")
            row = row[match.end():].lstrip()
    results = correlations(records)
    for method, values in results.items():
        reported = unique(re.escape(method) + r" (\d+) (\d+)" + rf" ({NUMBER})" * 4,
                          s7, f"S7 {method}")
        if tuple([str(v) for v in values[:2]] + [f"{v:.3f}" for v in values[2:]]) != reported:
            raise ValueError(f"{method}: calculated {values}, S7 reports {reported}")
    return results


def check_pdf(supplement, *, source_rows=None):
    import pymupdf

    with pymupdf.open(supplement) as doc:
        pages = [" ".join(p.get_text(sort=True).replace("−", "-").split()) for p in doc]
    tables = []
    for number, heading in [(6, "SMILES"), (7, "Correlations"), (9, "Docking scores")]:
        title = f"Supplementary Table S{number}. "
        matches = [p.partition(title)[2] for p in pages if title + heading in p]
        if len(matches) != 1:
            raise ValueError(f"Cannot identify S{number} in this PDF layout")
        tables.append(matches[0])
    return check(*tables, source_rows=source_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", nargs="?", type=Path)
    args = parser.parse_args()
    results = check_pdf(args.supplement) if args.supplement else correlations(table_rows())
    print("Method       n (S/I)    Pearson (S/I)    Spearman (S/I)")
    for method, (ns, ni, rs, ri, ss, si) in results.items():
        print(f"{method:12} {ns}/{ni}        {rs:6.3f} {ri:6.3f}    {ss:6.3f} {si:6.3f}")


if __name__ == "__main__":
    main()
