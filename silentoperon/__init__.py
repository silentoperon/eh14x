"""A small client for the EH14 X API.

EH14 X reads biological sequence: the human genome, marker genes, and
environmental DNA from seawater and sediment. It scores how expected each base
of a sequence is, tells a real read from a PCR artefact, places a sequence
that no database has a name for, and designs detection probes against a
pathogen.

    from silentoperon import Client

    c = Client()                      # reads SILENT_OPERON_API_KEY from the environment
    c.score("ATGCTTGTCTCAAAGATTAAGCC")
    c.chimera(read)                   # 250 to 332 bases
    c.place(read)                     # known taxon or new one
    c.embed(read)                     # the vector the placement reads
    c.place_job(fasta=open("run.fasta").read())   # a whole run, queued
    c.design("Trypanosoma")
    c.leakage(references, queries)    # does a benchmark hold its own answers

Request a key at https://silentoperon.com/key
"""

from .client import Client, SilentOperonError

__all__ = ["Client", "SilentOperonError"]
__version__ = "0.5.0"
