"""Does a benchmark hold copies of its own queries among its references?

A benchmark that asks which reference a query is nearest to measures
generalisation only when the query is not itself among the references. This
sends the two FASTA files to the service, which counts each query into one of
five classes and says how many a comparison of strings would have missed.

    python examples/06_does_a_benchmark_leak.py refs.fasta queries.fasta
    python examples/06_does_a_benchmark_leak.py refs.fasta queries.fasta labels.tsv

`labels.tsv` is optional: a query id, a tab, and 1 for known or 0 for novel.
With it the classes are counted per side. The flagged queries go to standard
output as a table.

One call takes up to 5,000 records a side inside a 2 MB body. The service
runs leakage_audit.py from github.com/silentoperon/barcode-leakage-audit, so
a larger benchmark can be counted with that file and gives the same classes.
"""
import sys
from silentoperon import Client


def main(references, queries, labels=None):
    sides = None
    if labels:
        sides = {}
        with open(labels) as f:
            for line in f:
                cells = line.rstrip("\n").split("\t")
                if len(cells) >= 2 and cells[0]:
                    sides[cells[0]] = int(cells[1])
    with open(references) as f:
        reference_text = f.read()
    with open(queries) as f:
        query_text = f.read()

    report = Client().leakage(reference_text, query_text, labels=sides)

    code = report["code"]
    print(report["summary"], file=sys.stderr)
    for name, count in report["per_class"].items():
        line = f"  {name:<20}{count:>7,}"
        if "per_class_per_side" in report:
            side = report["per_class_per_side"][name]
            line += f"   known {side['known']:,}  novel {side['novel']:,}"
        print(line, file=sys.stderr)
    print(f"counted by leakage_audit.py {code['version']}, "
          f"sha256 {code['sha256'][:16]}", file=sys.stderr)

    print("query\tclass\tshared_kmers\tnearest_reference")
    for row in report["flagged"]:
        print(row["query"], row["class"], row["shared_kmers"],
              row["nearest_reference"] or "", sep="\t")


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(*sys.argv[1:])
