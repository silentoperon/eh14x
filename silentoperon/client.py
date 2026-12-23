"""HTTP client for the EH14 X API. Standard library only, on purpose.

A client that needs six dependencies is a client that breaks on someone else's
machine six months from now. This uses urllib, so it works wherever Python
works.
"""

from __future__ import annotations

import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

# SILENT_OPERON_API_BASE is the name. BIOX_API_BASE still works: it is already
# set in the environment of anyone who installed the client before the rename.
BASE = (os.environ.get("SILENT_OPERON_API_BASE")
        or os.environ.get("BIOX_API_BASE")
        or "https://silentoperon.com")
AGENT = "silentoperon-python/0.5.0"


class SilentOperonError(RuntimeError):
    """The API said no, and the message says why."""


class Client:
    """Every call returns the parsed JSON, and carries the release that made it.

    That release string is worth keeping. Quote it in a paper and the same
    request returns the same answer later, against the same model.
    """

    def __init__(self, api_key: str | None = None, base: str = BASE,
                 timeout: float = 120.0, retries: int = 3):
        self.api_key = api_key or os.environ.get("SILENT_OPERON_API_KEY")
        if not self.api_key:
            raise SilentOperonError(
                "No API key. Request one at https://silentoperon.com/key and set it:\n"
                "    export SILENT_OPERON_API_KEY=...")
        self.base = base.rstrip("/")
        self.timeout = timeout
        self.retries = retries

    # -- the calls ---------------------------------------------------------

    def routes(self) -> dict[str, Any]:
        """Every route the service answers, and which of them need a key."""
        return self._get("/v1/")

    def openapi(self) -> dict[str, Any]:
        """The API as an OpenAPI 3.1 document, as the service states it now."""
        return self._get("/v1/openapi.json")

    def ready(self) -> dict[str, Any]:
        """Whether the service answers."""
        return self._get("/v1/health/ready")

    def models(self) -> dict[str, Any]:
        """What the model can do, and which release you are talking to."""
        return self._get("/v1/models")

    def score(self, sequence: str, place: bool = True,
              per_base: bool = True,
              reading_frames: bool = False) -> dict[str, Any]:
        """How expected is every base of a marker-gene sequence?

        The `conservation` field is the one to reach for: one number per base,
        high where the position is hard to vary. Those are the stretches that
        stayed the same across species, which is where a primer binds.
        """
        body: dict[str, Any] = {"sequence": sequence, "place": place,
                                "per_base": per_base}
        if reading_frames:
            body["reading_frames"] = True
        return self._post("/v1/sequence/score", body)

    def score_many(self, sequences: list[str], place: bool = True,
                   per_base: bool = False) -> dict[str, Any]:
        """Up to 200 sequences in one call."""
        return self._post("/v1/sequence/score",
                          {"sequences": list(sequences), "place": place,
                           "per_base": per_base})

    def place(self, sequence: str, top: int = 5) -> dict[str, Any]:
        """Does this sequence sit near anything in the reference?

        `placement_blend` runs from 0 to 1: high reads like the taxa in the
        reference, low does not. `neighbours` are the nearest reference groups
        with a name and a cosine. The answer carries no threshold, and says
        why: a cut on this score has a band and not a point.

        At least 100 bases; the first 512 are read. This is a different
        question from the `placement` field of `score`, which names the class
        a sequence sits nearest to whether or not it sits near anything.
        """
        return self._post("/v1/sequence/place",
                          {"sequence": sequence, "top": int(top)})

    def place_many(self, sequences: list[str], top: int = 5) -> dict[str, Any]:
        """Up to 20 sequences in one call, each placed as it would be alone.

        Answers come back under `sequences` in the order given. One that
        cannot be placed carries an `error` in its own position. The fields
        that describe the reference and not the sequence are under `shared`.
        A placement takes about four seconds, so a full list takes over a
        minute; for more than a few lists, use `place_job`.
        """
        return self._post("/v1/sequence/place",
                          {"sequences": list(sequences), "top": int(top)})

    def place_job(self, sequences: list[str] | None = None,
                  fasta: str | None = None, top: int = 5) -> dict[str, Any]:
        """Queue a whole run, up to 500 sequences, and get a job id back.

        Give `sequences`, or `fasta` as the text of a FASTA file; from a file
        the first word of each header comes back as `id` on its row. A job
        costs one call for every 20 sequences, one job runs at a time for a
        key, and the service holds jobs in memory: a restart forgets them.
        Follow it with `job` or `wait`.
        """
        if (sequences is None) == (fasta is None):
            raise ValueError("give either `sequences` or `fasta`")
        body: dict[str, Any] = {"top": int(top)}
        if sequences is not None:
            body["sequences"] = list(sequences)
        else:
            body["fasta"] = fasta
        return self._post("/v1/sequence/place/jobs", body)

    def job(self, job_id: str) -> dict[str, Any]:
        """How far a placement job is, and its answers once it is done.

        Free: asking does not count against the key. Needs the key the job
        was sent with.
        """
        return self._get("/v1/sequence/place/jobs/"
                         + urllib.parse.quote(str(job_id), safe=""))

    def wait(self, job_id: str, poll: float = 10.0,
             timeout: float | None = None, progress=None) -> dict[str, Any]:
        """Ask until the job is done or failed, and return its last state.

        `progress`, if given, is called with each state. A job that failed
        still carries the rows placed before it stopped, so it is returned
        and not raised; look at `status`.
        """
        begin = time.time()
        while True:
            state = self.job(job_id)
            if progress is not None:
                progress(state)
            if state.get("status") in ("done", "failed"):
                return state
            if timeout is not None and time.time() - begin > timeout:
                raise SilentOperonError(
                    f"job {job_id} was still {state.get('status')} after "
                    f"{timeout:.0f} s, at {state.get('done')} of "
                    f"{state.get('count')}")
            time.sleep(poll)

    def chimera(self, sequence: str | None = None,
                sequences: list[str] | None = None,
                threshold: float | None = None) -> dict[str, Any]:
        """Is this barcode read a real organism, or a PCR artefact?

        Give one `sequence` or up to 200 `sequences`. Every answer carries the
        AUC on held-out taxa, the floor, and the comparison against UCHIME, so
        the number travels with the call instead of living in a README.

        The heads were trained on reads of 250 to 332 and of 350 to 500
        bases. A read outside those ranges comes back refused rather than
        scored. `threshold` moves the score at which a read is called a
        chimera; the service uses 0.5 when it is left out.
        """
        if (sequence is None) == (sequences is None):
            raise ValueError("give either `sequence` or `sequences`")
        body: dict[str, Any] = {"sequence": sequence} if sequence is not None \
            else {"sequences": list(sequences or [])}
        if threshold is not None:
            body["threshold"] = float(threshold)
        return self._post("/v1/sequence/chimera", body)

    def forward(self, sequence: str,
                output_layers: list[str] | None = None) -> dict[str, Any]:
        """Per-base tensors as a base64 NPZ: probs, entropy, conservation.

        It does not return embeddings.
        """
        body: dict[str, Any] = {"sequence": sequence}
        if output_layers is not None:
            body["output_layers"] = list(output_layers)
        return self._post("/v1/sequence/forward", body)

    def embed(self, sequence: str, space: str = "trunk") -> dict[str, Any]:
        """The vector EH14 X makes of a sequence, under `embedding`.

        It is the vector the placement route reads, made by the same code.
        `space` is `trunk` for the model's own vector or `head` for that
        vector through the contrastive head, which is the space the
        placement route compares in. The first 512 bases are read.

        `space="kmer6"` involves no model: it returns the frequency of each
        of the 4,096 six-letter words. It is there because the trunk vector
        was measured against that count and ties it, on 16S and on CO1, so
        the count is the bar for anything built on the vector. Every `trunk`
        and `kmer6` answer carries that comparison under `against_counting`.

        The numbers are float32 written with nine significant digits:
        `numpy.asarray(answer["embedding"], dtype="float32")` gives back
        the vector the service computed. Vectors from two different
        `weights` fingerprints are not comparable.
        """
        return self._post("/v1/sequence/embed",
                          {"sequence": sequence, "space": space})

    def embed_many(self, sequences: list[str],
                   space: str = "trunk") -> dict[str, Any]:
        """Vectors for up to 50 sequences in one call, in the order given.

        The answers are under `sequences`, each with its `index`; one that
        cannot be read carries an `error` in its own position. What
        describes the vectors and not a sequence is stated once, under
        `shared`. A vector takes about a second.
        """
        return self._post("/v1/sequence/embed",
                          {"sequences": list(sequences), "space": space})

    def leakage(self, references: str, queries: str,
                labels: dict[str, int] | None = None, k: int | None = None,
                near: float | None = None) -> dict[str, Any]:
        """Count the queries of a benchmark that already sit in its references.

        `references` and `queries` are the text of two FASTA files. Each
        query comes back in one of five classes: `exact`,
        `reverse_complement`, `contained`, `near` or `clean`. A comparison
        of strings finds the first and none of the next three.

        `labels` maps a query id to 1 for known or 0 for novel; with it
        every class is counted per side, because a leaked known query
        raises an AUC and a leaked novel one lowers it. `k` is the k-mer
        length (1 to 32) and `near` the share of a query's k-mers found in
        one reference that counts as near; the service uses 32 and 0.90
        when they are left out.

        No model is involved. The service runs leakage_audit.py from
        github.com/silentoperon/barcode-leakage-audit and says which
        version and SHA-256 under `code`. One call takes up to 5,000
        records a side inside a 2 MB body; for more, run that file.
        """
        body: dict[str, Any] = {"references": references, "queries": queries}
        if labels is not None:
            body["labels"] = {str(name): int(side)
                              for name, side in labels.items()}
        if k is not None:
            body["k"] = int(k)
        if near is not None:
            body["near"] = float(near)
        return self._post("/v1/benchmark/leakage", body)

    def generate(self, sequence: str = "", num_tokens: int = 200,
                 temperature: float = 0.9, top_k: int = 4,
                 top_p: float = 1.0, organism: str | None = None) -> dict[str, Any]:
        """Continue a sequence, or write one for a lineage."""
        body = {"sequence": sequence, "num_tokens": int(num_tokens),
                "temperature": float(temperature), "top_k": int(top_k),
                "top_p": float(top_p)}
        if organism:
            body["organism"] = organism
        return self._post("/v1/sequence/generate", body)

    def design(self, genus: str | None = None, rounds: int = 6) -> dict[str, Any]:
        """Write a detection probe for a pathogen.

        Call without `genus` to see which targets it answers for. What comes
        back is a candidate, not a validated assay, and every answer says so.
        """
        body: dict[str, Any] = {"rounds": int(rounds)}
        if genus:
            body["genus"] = genus
        return self._post("/v1/design", body)

    def targets(self) -> list[dict[str, Any]]:
        """The pathogens `design` will answer for."""
        return self.design().get("targets", [])

    # -- plumbing ----------------------------------------------------------

    def _get(self, path: str) -> dict[str, Any]:
        return self._send(urllib.request.Request(
            self.base + path, headers=self._headers()))

    def _post(self, path: str, body: dict[str, Any]) -> dict[str, Any]:
        return self._send(urllib.request.Request(
            self.base + path, json.dumps(body).encode(),
            {**self._headers(), "Content-Type": "application/json"}))

    def _headers(self) -> dict[str, str]:
        return {"Authorization": f"Bearer {self.api_key}", "User-Agent": AGENT}

    def _send(self, request) -> dict[str, Any]:
        wacht = 1.0
        for poging in range(self.retries):
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as r:
                    return json.loads(r.read())
            except urllib.error.HTTPError as exc:
                body = exc.read().decode(errors="replace")
                try:
                    melding = json.loads(body).get("error", body)
                except json.JSONDecodeError:
                    melding = body[:300]
                # 429 and 5xx are worth waiting out; a 400 will not fix itself.
                if exc.code in (429, 500, 502, 503, 504) and poging < self.retries - 1:
                    time.sleep(wacht)
                    wacht *= 2
                    continue
                raise SilentOperonError(f"HTTP {exc.code}: {melding}") from None
            except (urllib.error.URLError, TimeoutError) as exc:
                if poging < self.retries - 1:
                    time.sleep(wacht)
                    wacht *= 2
                    continue
                raise SilentOperonError(f"Could not reach {self.base}: {exc}") from None
        raise SilentOperonError("unreachable")
