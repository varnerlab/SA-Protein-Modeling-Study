"""Verify the archived comparison, natural FASTAs, statistical inputs and reported follow-up files."""

from collections import Counter

from census import ROOT, check, digest, read
from intact import BASE, verify
from integrity_check import main as check_archive


def main():
    check_archive()
    _, _, ledger = verify()
    files = read(BASE/"checksums.csv")
    check(len(files) == len({r["file"] for r in files}) == 45, "incomplete follow-up manifest")
    for r in files:
        check(digest(ROOT/r["file"]) == r["sha256"], r["file"])
    print(len(files), "follow-up files match their recorded hashes.")
    # Every accepted domain must contribute to one test split and four training splits.
    fits = read(BASE/"fits.csv")
    cases = Counter((r["pfam"], r["fold"]) for r in fits)
    check(len(cases) == len(fits) == 675, "repeated or missing fit")
    for panel in ("primary", "supplement"):
        rows = [r for r in ledger if r["panel"] == panel and r["eligible"]]
        group = [r for r in fits if r["panel"] == panel]
        for r in group:
            family = [item for item in rows if item["pfam"] == r["pfam"]]
            for test, count, total in [(True, "held", "test_labels"), (False, "n", "training_labels")]:
                part = [item for item in family if (item["fold"] == int(r["fold"])) == test]
                check(len(part) == int(r[count]) and sum(item["length"] for item in part) == int(r[total]),
                      ("lost rows or observations", r["pfam"], r["fold"]))
        check(sum(int(r["held"]) for r in group) == len(rows), panel)
        print(panel, len(rows), "test rows,", sum(item["length"] for item in rows),
              "test labels and four training appearances per row verified.")


if __name__ == "__main__":
    main()
