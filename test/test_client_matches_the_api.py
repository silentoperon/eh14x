"""The client says what the API says, route by route and field by field.

`silentoperon/openapi.json` is the document the service publishes at
/v1/openapi.json, stored here on the day the client was last brought up to
date. These tests send nothing: they catch each request before it leaves and
hold it against that document. They fail when

  - the service has a route no method of the client calls,
  - a method calls a path, or with a verb, the document does not have,
  - a method sends a field the route does not read,
  - a route reads a field no method can send,
  - a method leaves a key out where one is asked.

Run them after replacing the stored document with a fresh one and they list
what the client is behind on. They need no key and no network:

    python -m unittest discover -s test -p "test_client*.py" -v

With `--live` as the last argument the stored document is first compared
with the one the service gives now, which does need the network:

    python test/test_client_matches_the_api.py --live
"""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from silentoperon import Client  # noqa: E402

SPEC = json.loads((ROOT / "silentoperon" / "openapi.json").read_text("utf-8"))
SEQ = "ACGT" * 30


class Caught(Exception):
    pass


class Recorder(Client):
    """A client whose requests stop at the door."""

    def __init__(self):
        super().__init__(api_key="so_not_a_real_key", base="https://example.invalid")
        self.seen = []

    def _send(self, request):
        body = json.loads(request.data) if request.data else None
        path = request.full_url[len(self.base):]
        self.seen.append((request.get_method(), path, body,
                          request.get_header("Authorization")))
        return {"status": "done", "targets": []}


# Every way the client can call each route. Together the calls for a route
# must be able to send every field the route reads.
CALLS = {
    ("GET", "/v1/"): [lambda c: c.routes()],
    ("GET", "/v1/openapi.json"): [lambda c: c.openapi()],
    ("GET", "/v1/models"): [lambda c: c.models()],
    ("GET", "/v1/health/ready"): [lambda c: c.ready()],
    ("POST", "/v1/sequence/score"): [
        lambda c: c.score(SEQ, reading_frames=True),
        lambda c: c.score_many([SEQ, SEQ])],
    ("POST", "/v1/sequence/place"): [
        lambda c: c.place(SEQ, top=3),
        lambda c: c.place_many([SEQ, SEQ], top=3)],
    ("POST", "/v1/sequence/place/jobs"): [
        lambda c: c.place_job(sequences=[SEQ]),
        lambda c: c.place_job(fasta=">a\n" + SEQ)],
    ("GET", "/v1/sequence/place/jobs/{id}"): [
        lambda c: c.job("abc"), lambda c: c.wait("abc", poll=0)],
    ("POST", "/v1/sequence/chimera"): [
        lambda c: c.chimera(SEQ, threshold=0.4),
        lambda c: c.chimera(sequences=[SEQ])],
    ("POST", "/v1/sequence/generate"): [
        lambda c: c.generate(SEQ, organism="Bacteria")],
    ("POST", "/v1/sequence/forward"): [
        lambda c: c.forward(SEQ, output_layers=["probs"])],
    ("POST", "/v1/design"): [
        lambda c: c.design("Trypanosoma"), lambda c: c.targets()],
    ("POST", "/v1/sequence/embed"): [
        lambda c: c.embed(SEQ, space="head"),
        lambda c: c.embed_many([SEQ, SEQ], space="kmer6")],
    ("POST", "/v1/benchmark/leakage"): [
        lambda c: c.leakage(">r\n" + SEQ, ">q\n" + SEQ),
        lambda c: c.leakage(">r\n" + SEQ, ">q\n" + SEQ, labels={"q": 1},
                            k=16, near=0.95)],
}


def routes():
    return {(verb.upper(), path): op
            for path, ops in SPEC["paths"].items() for verb, op in ops.items()}


def fields(op):
    body = op.get("requestBody", {}).get("content", {})
    return set(body.get("application/json", {}).get("schema", {})
               .get("properties", {}))


def matches(template, path):
    a, b = template.strip("/").split("/"), path.strip("/").split("/")
    return len(a) == len(b) and all(
        x == y or (x.startswith("{") and y) for x, y in zip(a, b))


class TheClientMatchesTheApi(unittest.TestCase):
    def test_every_route_has_a_method_and_no_method_has_a_route_of_its_own(self):
        self.assertEqual(set(CALLS), set(routes()))

    def test_each_call_goes_where_the_document_says(self):
        for (verb, template), calls in CALLS.items():
            op = routes()[(verb, template)]
            for call in calls:
                c = Recorder()
                call(c)
                self.assertTrue(c.seen, template)
                for seen_verb, path, body, key in c.seen:
                    self.assertEqual(seen_verb, verb, template)
                    self.assertTrue(matches(template, path), (template, path))
                    self.assertLessEqual(set(body or {}), fields(op),
                                         (template, sorted(body or {})))
                    if "security" in op:
                        self.assertTrue(key and key.startswith("Bearer "))

    def test_every_field_a_route_reads_can_be_sent(self):
        for (verb, template), calls in CALLS.items():
            sent = set()
            for call in calls:
                c = Recorder()
                call(c)
                for _verb, _path, body, _key in c.seen:
                    sent |= set(body or {})
            self.assertEqual(sent, fields(routes()[(verb, template)]),
                             template)

    def test_required_fields_are_sent(self):
        for (verb, template), calls in CALLS.items():
            schema = (routes()[(verb, template)].get("requestBody", {})
                      .get("content", {}).get("application/json", {})
                      .get("schema", {}))
            for call in calls:
                c = Recorder()
                call(c)
                for _verb, _path, body, _key in c.seen:
                    self.assertLessEqual(set(schema.get("required", [])),
                                         set(body or {}), template)
                    either = schema.get("anyOf")
                    if either and body is not None:
                        self.assertTrue(any(
                            set(x["required"]) <= set(body) for x in either),
                            (template, sorted(body)))

    def test_the_checks_can_fail(self):
        """A detector that reports nothing proves nothing until it has been
        shown to find a fault that is known to be there."""
        c = Recorder()
        c._post("/v1/sequence/place", {"sequence": SEQ, "treshold": 1})
        _verb, _path, body, _key = c.seen[0]
        op = routes()[("POST", "/v1/sequence/place")]
        self.assertFalse(set(body) <= fields(op))
        self.assertFalse(matches("/v1/sequence/place/jobs/{id}",
                                 "/v1/sequence/place/jobs"))
        self.assertFalse(matches("/v1/sequence/place/jobs/{id}",
                                 "/v1/sequence/place/jobs/a/b"))

    def test_asking_for_a_job_quotes_its_id(self):
        c = Recorder()
        c.job("a/b?c")
        self.assertEqual(c.seen[0][1], "/v1/sequence/place/jobs/a%2Fb%3Fc")

    def test_one_of_two_is_asked_for(self):
        c = Recorder()
        for bad in (lambda: c.place_job(), lambda: c.chimera(),
                    lambda: c.place_job(sequences=[SEQ], fasta=">a\n" + SEQ)):
            with self.assertRaises(ValueError):
                bad()
        self.assertEqual(c.seen, [])


def live():
    import urllib.request
    url = SPEC["servers"][0]["url"] + "/v1/openapi.json"
    with urllib.request.urlopen(url, timeout=30) as r:
        now = json.loads(r.read())
    if now == SPEC:
        print("the stored document is the one the service gives now")
        return 0
    stored, served = routes(), {
        (v.upper(), p): op for p, ops in now["paths"].items()
        for v, op in ops.items()}
    for key in sorted(set(stored) ^ set(served)):
        print("only", "stored" if key in stored else "served", *key)
    for key in sorted(set(stored) & set(served)):
        if fields(stored[key]) != fields(served[key]):
            print("fields differ", *key,
                  sorted(fields(stored[key]) ^ fields(served[key])))
    print("the stored document is behind the service; replace it and rerun")
    return 1


if __name__ == "__main__":
    if sys.argv[-1] == "--live":
        sys.exit(live())
    unittest.main()
