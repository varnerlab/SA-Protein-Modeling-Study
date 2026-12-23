"""Reconstruct benchmark tables in a temporary directory and compare them with the reported copies."""

from pathlib import Path
import sys
import tempfile
import shutil

import census
from census import OUT, check, digest
import score, reverse, summarize, additional_scores, additional_selection, potts_validate, potts_results, potts_starts


def check_tables(folder):
    # Redirect every report writer to a fresh directory. Production inputs remain read-only.
    with tempfile.TemporaryDirectory() as scratch:
        work=Path(scratch)
        for name in ("cohort","partitions"):
            shutil.copyfile(OUT/(name+".csv"),work/(name+".csv"))
        for module in (census,score,reverse,summarize,additional_scores):
            module.OUT=work
        score.main(folder)
        reverse.main(folder)
        summarize.main()
        controls=work/"comparators"
        controls.mkdir()
        additional_scores.main(folder,report=controls)
        additional_selection.REPORT=controls
        additional_selection.write=lambda name,rows: additional_scores.write(name,rows,controls)
        additional_selection.main(folder)
        potts=work/"potts"
        potts.mkdir()
        additional_scores.main(folder,("potts",),potts,"potts")
        potts_results.REPORT=potts_starts.REPORT=potts_validate.REPORT=potts
        potts_results.origins(folder)
        potts_starts.compare(folder)
        files=[p.relative_to(work) for p in work.rglob("*.csv") if p.name not in ("cohort.csv","partitions.csv")]
        check(len(files)==24,files)
        for path in files:
            check(digest(OUT/path)==digest(work/path),path)
        print(len(files),"reconstructed score and diagnostic tables identical to the reported files.")


if __name__=="__main__":
    check_tables(Path(sys.argv[1]))
