"""Known or new, for every read in a FASTA file.

`place` asks whether a sequence sits near anything in the reference. One
placement takes about four seconds, so a file does not fit in one request: it
goes into a queue, 500 reads to a job, and this waits for each job in turn.

    python examples/05_place_a_run.py reads.fasta > placed.tsv

A job costs one call for every 20 reads. The service keeps jobs in memory, so
a restart on its side forgets one that is waiting; this then stops with the
404 the service gives, and the file can be sent again.
"""
import sys
from silentoperon import Client

JOB = 500          # the most the service takes in one job


def records(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:], []
            elif line and name is not None:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts)


def progress(state):
    wait = state.get("estimated_seconds")
    print(f"  {state['status']:<8}{state['done']:>4} of {state['count']}"
          + (f", about {wait} s to go" if wait is not None else ""),
          file=sys.stderr)


if len(sys.argv) < 2:
    raise SystemExit("usage: python examples/05_place_a_run.py reads.fasta")

c = Client()
reads = list(records(sys.argv[1]))
print(f"{len(reads)} reads, {-(-len(reads) // JOB)} job(s)", file=sys.stderr)
print("id\tplacement_blend\tnearest\tcosine\tnote")

for start in range(0, len(reads), JOB):
    block = reads[start:start + JOB]
    text = "".join(f">{name}\n{seq}\n" for name, seq in block)
    job = c.place_job(fasta=text, top=1)
    print(f"job {job['job']}: {job['count']} reads, "
          f"{job['calls_charged']} calls", file=sys.stderr)
    done = c.wait(job["job"], poll=15, progress=progress)
    for row in done.get("sequences", []):
        if "error" in row:
            print(f"{row.get('id', row['index'])}\t\t\t\t{row['error']}")
            continue
        near = (row.get("neighbours") or [{}])[0]
        note = "outside calibration" if "outside_calibration" in row else ""
        print(f"{row.get('id', row['index'])}\t{row['placement_blend']}\t"
              f"{near.get('name') or near.get('taxon', '')}\t"
              f"{near.get('cosine', '')}\t{note}")
    if done.get("status") == "failed":
        raise SystemExit(f"job {job['job']} stopped: {done.get('error')}")
