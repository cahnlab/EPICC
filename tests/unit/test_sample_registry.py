"""Sample registration (dev/docs/sample-uid-cache.md, step 2): UIDs from
input data, the manifest, probes and their failure modes. No network: the
probes are replaced, or urllib is."""

import email.message
import io
import json
import os
import re
import sys
import time
import urllib.error
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import sample_registry as reg  # noqa: E402
from sample_registry import RegistrationError, register  # noqa: E402


def fake_probe(table):
    """A probe_fn serving remote records from a dict, local files for real."""
    calls = []

    def probe(token):
        calls.append(token)
        if reg.kind(token) == "local":
            return reg.probe(token)
        if token not in table:
            raise RegistrationError(f"{token}: HTTP 404")
        return {"kind": reg.kind(token), **table[token]}
    probe.calls = calls
    return probe


SRA = {f"SRR{i}": {"key": f"sra:SRR{i}", "library_layout": "PAIRED"} for i in range(1, 6)}


def manifest(out):
    return json.loads((Path(out) / ".epicc" / "manifest.json").read_text())


# --- UIDs -----------------------------------------------------------------------

class TestUid:
    def test_name_does_not_matter(self, tmp_path):
        p = fake_probe(SRA)
        a, _ = register([("WT_RNA_rep1", "SRR1", "PE")], tmp_path / "a", probe_fn=p)
        b, _ = register([("mutant_RNA_rep1", "SRR1", "PE")], tmp_path / "b", probe_fn=p)
        assert a["WT_RNA_rep1"] == b["mutant_RNA_rep1"]
        assert len(a["WT_RNA_rep1"]) == 9

    def test_merge_order_does_not_matter_but_mate_order_does(self, tmp_path):
        p = fake_probe(SRA)
        u, _ = register([("a", "SRR1+SRR2", "PE"), ("b", "SRR2+SRR1", "PE")],
                        tmp_path, probe_fn=p)
        assert u["a"] == u["b"]
        r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
        r1.write_text("x")
        r2.write_text("yy")
        u, _ = register([("c", f"{r1},{r2}", "PE"), ("d", f"{r2},{r1}", "PE")],
                        tmp_path, probe_fn=p)
        assert u["c"] != u["d"]

    def test_different_inputs_differ(self, tmp_path):
        u, _ = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], tmp_path,
                        probe_fn=fake_probe(SRA))
        assert u["a"] != u["b"]

    def test_local_key_without_hashing_is_real_path_and_size(self, tmp_path):
        f = tmp_path / "reads.fq.gz"
        f.write_text("abc")
        link = tmp_path / "link.fq.gz"
        link.symlink_to(f)
        copy = tmp_path / "copy.fq.gz"
        copy.write_text("abc")
        u, _ = register([("a", str(f), "SE"), ("b", str(link), "SE"),
                         ("c", str(copy), "SE")], tmp_path / "o", hash_local=False)
        assert u["a"] == u["b"] != u["c"]
        f.write_text("abcd")                       # new size: new UID
        u2, notes = register([("a", str(f), "SE")], tmp_path / "o", hash_local=False)
        assert u2["a"] != u["a"]
        assert any("new UID" in n for n in notes)

    def test_prefix_length(self, tmp_path):
        u, _ = register([("a", "SRR1", "PE")], tmp_path, prefix=12, probe_fn=fake_probe(SRA))
        assert len(u["a"]) == 13 and u["a"].startswith("s")
        assert manifest(tmp_path)["uid_prefix_length"] == 12


class TestUidForm:
    def test_crockford_base32(self):
        assert reg._base32(bytes(32)) == "0" * 52
        # 0xff.. -> all ones, the last character carrying 1 data bit + 4 padding
        assert reg._base32(b"\xff" * 32) == "z" * 51 + "g"
        assert reg._base32(b"\x08" + bytes(31)) == "1" + "0" * 51

    def test_uids_are_lowercase_alphanumeric_starting_with_s(self, tmp_path):
        rows = [(f"x{i}", f"SRR{i}", "PE") for i in range(1, 200)]
        table = {f"SRR{i}": {"key": f"sra:SRR{i}"} for i in range(1, 200)}
        u, _ = register(rows, tmp_path, probe_fn=fake_probe(table))
        for uid in u.values():
            assert re.fullmatch(r"s[0-9a-hjkmnp-tv-z]{8}", uid), uid


# --- the manifest -----------------------------------------------------------------

class TestManifest:
    def test_contents(self, tmp_path):
        register([("a", "SRR1+SRR2", "PE")], tmp_path, probe_fn=fake_probe(SRA))
        m = manifest(tmp_path)
        assert m["schema"] == reg.SCHEMA
        assert set(m["sources"]) == {"SRR1", "SRR2"}
        e = m["samples"]["a"]
        assert e["read_files"] == "SRR1+SRR2" and e["inputs"] == [["SRR1"], ["SRR2"]]
        assert e["uid"] == "s" + e["digest"][:8]

    def test_remote_inputs_are_probed_once(self, tmp_path):
        p = fake_probe(SRA)
        register([("a", "SRR1", "PE")], tmp_path, probe_fn=p)
        register([("renamed", "SRR1", "PE"), ("b", "SRR2", "PE")], tmp_path, probe_fn=p)
        assert p.calls == ["SRR1", "SRR2"]

    def test_unchanged_run_does_not_write(self, tmp_path):
        p = fake_probe(SRA)
        f = tmp_path / "r.fq"
        f.write_text("x")
        register([("a", "SRR1", "PE"), ("b", str(f), "SE")], tmp_path, probe_fn=p)
        path = tmp_path / ".epicc" / "manifest.json"
        before = path.stat().st_mtime_ns
        os.utime(path, ns=(before - 10**9, before - 10**9))
        _, notes = register([("a", "SRR1", "PE"), ("b", str(f), "SE")], tmp_path, probe_fn=p)
        assert path.stat().st_mtime_ns == before - 10**9
        assert notes == []

    def test_old_samples_are_kept(self, tmp_path):
        p = fake_probe(SRA)
        register([("a", "SRR1", "PE")], tmp_path, probe_fn=p)
        register([("b", "SRR2", "PE")], tmp_path, probe_fn=p)
        assert set(manifest(tmp_path)["samples"]) == {"a", "b"}

    def test_local_mtime_change_with_same_content(self, tmp_path):
        f = tmp_path / "r.fq"
        f.write_text("x")
        u, _ = register([("a", str(f), "SE")], tmp_path)
        os.utime(f, (1, 1))
        u2, notes = register([("a", str(f), "SE")], tmp_path)
        assert u == u2 and notes == []          # the hash settles it
        assert manifest(tmp_path)["sources"][str(f.resolve())]["mtime"] == 1

    def test_local_mtime_change_is_reported_without_hashing(self, tmp_path):
        f = tmp_path / "r.fq"
        f.write_text("x")
        u, _ = register([("a", str(f), "SE")], tmp_path, hash_local=False)
        os.utime(f, (1, 1))
        u2, notes = register([("a", str(f), "SE")], tmp_path, hash_local=False)
        assert u == u2
        assert any("modified since it was registered" in n for n in notes)
        assert manifest(tmp_path)["sources"][str(f.resolve())]["mtime"] == 1

    def test_schema_mismatch(self, tmp_path):
        (tmp_path / ".epicc").mkdir()
        (tmp_path / ".epicc" / "manifest.json").write_text('{"schema": 99}')
        with pytest.raises(RegistrationError, match="schema 99"):
            register([("a", "SRR1", "PE")], tmp_path, probe_fn=fake_probe(SRA))


# --- off, and reading without writing -----------------------------------------------

class TestOff:
    def test_off_uses_no_network(self, tmp_path):
        def no_net(token):
            raise AssertionError("off must not probe")
        u, _ = register([("a", "SRR1", "PE"), ("b", "https://x.org/r.fq.gz", "SE")],
                        tmp_path, mode="off", probe_fn=no_net)
        assert set(u) == {"a", "b"}
        # the UIDs are recorded, so cluster jobs read them back
        assert manifest(tmp_path)["samples"]["a"]["uid"] == u["a"]

    def test_off_keeps_sra_and_local_uids(self, tmp_path):
        fq = tmp_path / "r.fq.gz"
        fq.write_bytes(b"@r\nA\n+\nI\n")
        rows = [("a", "SRR1", "PE"), ("b", str(fq), "SE")]
        on, _ = register(rows, tmp_path / "on", probe_fn=fake_probe(SRA))
        off, _ = register(rows, tmp_path / "off", mode="off")
        assert on == off

    def test_off_keys_an_unregistered_url_on_the_string(self, tmp_path):
        url = "https://x.org/r.fq.gz"
        on, _ = register([("a", url, "SE")], tmp_path / "on",
                         probe_fn=fake_probe({url: {"key": f"http:{url}:10"}}))
        off, _ = register([("a", url, "SE")], tmp_path / "off", mode="off")
        assert on["a"] != off["a"]
        assert reg.probe_declared("s3://b/k.fq.gz")["key"] == "declared:https://b.s3.amazonaws.com/k.fq.gz"

    def test_off_keeps_a_registered_url(self, tmp_path):
        url = "https://x.org/r.fq.gz"
        on, _ = register([("a", url, "SE")], tmp_path,
                         probe_fn=fake_probe({url: {"key": f"http:{url}:10"}}))
        off, _ = register([("a", url, "SE")], tmp_path, mode="off")
        assert on == off

    def test_on_probes_what_off_only_declared(self, tmp_path):
        url = "https://x.org/r.fq.gz"
        off, _ = register([("a", url, "SE")], tmp_path, mode="off")
        on, _ = register([("a", url, "SE")], tmp_path,
                         probe_fn=fake_probe({url: {"key": f"http:{url}:10"}}))
        assert manifest(tmp_path)["sources"][url]["key"] == f"http:{url}:10"
        assert on["a"] != off["a"]


class TestReadOnly:
    def test_cluster_jobs_read_the_manifest(self, tmp_path):
        url = "https://x.org/r.fq.gz"
        rows = [("a", "SRR1", "PE"), ("b", url, "SE")]
        main, _ = register(rows, tmp_path,
                           probe_fn=fake_probe({**SRA, url: {"key": f"http:{url}:10"}}))
        before = (tmp_path / ".epicc" / "manifest.json").stat().st_mtime_ns

        def no_net(token):
            raise AssertionError("a cluster job must not probe")
        job, notes = register(rows, tmp_path, probe_fn=no_net, write=False)
        assert job == main and notes == []
        assert (tmp_path / ".epicc" / "manifest.json").stat().st_mtime_ns == before

    def test_cluster_jobs_do_not_look_at_local_files(self, tmp_path):
        # A node may reach the file under another path, or not at all: the
        # job takes the UID the main process planned with.
        fq = tmp_path / "r.fq.gz"
        fq.write_bytes(b"@r\nA\n+\nI\n")
        main, _ = register([("a", str(fq), "SE")], tmp_path)
        fq.write_bytes(b"@r\nAC\n+\nII\n")            # new size
        job, _ = register([("a", str(fq), "SE")], tmp_path, write=False)
        assert job == main

    def test_unregistered_input_is_an_error(self, tmp_path):
        register([("a", "SRR1", "PE")], tmp_path, probe_fn=fake_probe(SRA))
        with pytest.raises(RegistrationError, match="never registered"):
            register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], tmp_path, write=False)


class TestMissingLocal:
    def test_registered_file_that_is_gone_keeps_its_uid(self, tmp_path):
        fq = tmp_path / "r.fq.gz"
        fq.write_bytes(b"@r\nA\n+\nI\n")
        first, _ = register([("a", str(fq), "SE")], tmp_path)
        fq.unlink()
        for mode in ("on", "offline", "off"):
            again, notes = register([("a", str(fq), "SE")], tmp_path, mode=mode)
            assert again == first
            assert any("is missing" in n for n in notes)


# --- failures -----------------------------------------------------------------------

class TestFailures:
    def test_missing_local_file(self, tmp_path):
        with pytest.raises(RegistrationError, match="No such file"):
            register([("a", str(tmp_path / "nope.fq.gz"), "SE")], tmp_path)

    def test_every_failure_is_listed(self, tmp_path):
        with pytest.raises(reg.ProbeError) as e:
            register([("a", "SRR9", "PE"), ("b", "https://h/x.fq.gz", "SE"),
                      ("c", "SRR1", "PE")], tmp_path, probe_fn=fake_probe(SRA))
        assert "SRR9" in str(e.value) and "https://h/x.fq.gz" in str(e.value)
        assert not (tmp_path / ".epicc" / "manifest.json").exists()

    def test_offline_needs_remote_inputs_registered(self, tmp_path):
        p = fake_probe(SRA)
        register([("a", "SRR1", "PE")], tmp_path, probe_fn=p)
        u, _ = register([("a", "SRR1", "PE")], tmp_path, mode="offline", probe_fn=p)
        assert "a" in u
        with pytest.raises(RegistrationError, match="never registered:\n  SRR2"):
            register([("b", "SRR2", "PE")], tmp_path, mode="offline", probe_fn=p)
        assert p.calls == ["SRR1"]

    def test_offline_still_checks_local_files(self, tmp_path):
        with pytest.raises(RegistrationError, match="No such file"):
            register([("a", str(tmp_path / "gone.fq"), "SE")], tmp_path, mode="offline")

    def test_collision_is_an_error(self, tmp_path, monkeypatch):
        monkeypatch.setattr(reg, "sample_digest",
                            lambda keys: "SAMEPREFIX" + keys[0][0][-1])
        with pytest.raises(RegistrationError) as e:
            register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], tmp_path,
                     probe_fn=fake_probe(SRA))
        msg = str(e.value)
        assert "UID sSAMEPREF is shared" in msg
        assert "a: SRR1 (digest SAMEPREFIX1)" in msg and "b: SRR2 (digest SAMEPREFIX2)" in msg
        assert "uid_prefix_length" in msg
        # a longer prefix tells them apart
        u, _ = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], tmp_path,
                        prefix=11, probe_fn=fake_probe(SRA))
        assert u == {"a": "sSAMEPREFIX1", "b": "sSAMEPREFIX2"}

    def test_layout_disagreement_is_reported(self, tmp_path):
        _, notes = register([("a", "SRR1", "SE")], tmp_path, probe_fn=fake_probe(SRA))
        assert any("Read_layout is SE, ENA lists the run as PAIRED" in n for n in notes)


class TestSettings:
    @pytest.mark.parametrize("value,mode", [
        (None, "on"), ("on", "on"), (True, "on"), (False, "off"),
        ("offline", "offline"), ("OFF", "off"),
    ])
    def test_modes(self, value, mode):
        cfg = {} if value is None else {"sample_registration": value}
        assert reg.registration_settings(cfg) == (mode, 8)

    @pytest.mark.parametrize("cfg", [
        {"sample_registration": "sometimes"}, {"uid_prefix_length": 5}, {"uid_prefix_length": 53},
        {"uid_prefix_length": "8"}, {"uid_prefix_length": True},
    ])
    def test_bad(self, cfg):
        with pytest.raises(RegistrationError):
            reg.registration_settings(cfg)

    def test_shipped_options(self):
        import yaml
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        assert reg.registration_settings(cfg) == ("on", 8)


# --- probes, with urllib replaced ---------------------------------------------------

class FakeNet:
    """urlopen stand-in: url -> list of responses (status, headers, body) or
    exceptions, consumed in order; the last one repeats."""

    def __init__(self, routes):
        self.routes = routes
        self.seen = []

    def __call__(self, req, timeout=None):
        url = req.full_url
        self.seen.append((req.get_method(), url, dict(req.header_items())))
        for prefix, responses in self.routes.items():
            if url.startswith(prefix):
                r = responses.pop(0) if len(responses) > 1 else responses[0]
                if isinstance(r, Exception):
                    raise r
                status, headers, body = r
                msg = email.message.Message()
                for k, v in headers.items():
                    msg[k] = v
                if status >= 400:
                    raise urllib.error.HTTPError(url, status, "err", msg, io.BytesIO())
                resp = io.BytesIO(body)
                resp.status, resp.headers = status, msg
                return _Ctx(resp)
        raise AssertionError(f"unexpected request {url}")


class _Ctx:
    def __init__(self, resp):
        self.resp = resp

    def __enter__(self):
        return self.resp

    def __exit__(self, *a):
        return False


@pytest.fixture
def net(monkeypatch):
    monkeypatch.setattr(reg.time, "sleep", lambda s: None)

    def install(routes):
        fake = FakeNet(routes)
        monkeypatch.setattr(reg.urllib.request, "urlopen", fake)
        return fake
    return install


ENA_ROW = (b"run_accession\tfastq_md5\tfastq_bytes\tread_count\tlibrary_layout\n"
           b"SRR1\taa;bb\t10;20\t5\tPAIRED\n")


class TestProbes:
    def test_sra_from_ena(self, net):
        net({"https://www.ebi.ac.uk/": [(200, {}, ENA_ROW)]})
        rec = reg.probe("SRR1")
        assert rec["key"] == "sra:SRR1"
        assert rec["fastq_md5"] == ["aa", "bb"] and rec["fastq_bytes"] == [10, 20]
        assert rec["read_count"] == 5 and rec["library_layout"] == "PAIRED"

    def test_sra_ncbi_fallback(self, net):
        net({"https://www.ebi.ac.uk/": [(200, {}, b"run_accession\tfastq_md5\n")],
             "https://eutils.ncbi.nlm.nih.gov/": [
                 (200, {}, b'{"esearchresult": {"count": "1"}}')]})
        rec = reg.probe("SRR1")
        assert rec["method"] == "ncbi-esearch" and rec["key"] == "sra:SRR1"

    def test_sra_unknown(self, net):
        net({"https://www.ebi.ac.uk/": [(200, {}, b"run_accession\n")],
             "https://eutils.ncbi.nlm.nih.gov/": [
                 (200, {}, b'{"esearchresult": {"count": "0"}}')]})
        with pytest.raises(RegistrationError, match="no such run"):
            reg.probe("SRR1")

    def test_retries_then_gives_up(self, net):
        fake = net({"https://www.ebi.ac.uk/": [urllib.error.URLError("down")],
                    "https://eutils.ncbi.nlm.nih.gov/": [urllib.error.URLError("down")]})
        with pytest.raises(RegistrationError, match="could not reach"):
            reg.probe("SRR1")
        assert len(fake.seen) == 2 * reg.ATTEMPTS

    def test_retry_recovers(self, net):
        net({"https://www.ebi.ac.uk/": [(503, {}, b""), (200, {}, ENA_ROW)]})
        assert reg.probe("SRR1")["method"] == "ena-filereport"

    def test_s3_keyed_on_etag(self, net):
        fake = net({"https://bucket.s3.amazonaws.com/k/r.fq.gz": [
            (200, {"Content-Length": "42", "ETag": '"abc"', "x-amz-version-id": "v1"}, b"")]})
        rec = reg.probe("s3://bucket/k/r.fq.gz")
        assert rec["key"] == "s3:abc:42" and rec["version_id"] == "v1"
        assert fake.seen[0][0] == "HEAD"

    def test_http_keyed_on_url_and_size(self, net):
        net({"https://h/r.fq.gz": [(200, {"Content-Length": "7", "ETag": '"1-2-3"'}, b"")]})
        rec = reg.probe("https://h/r.fq.gz")
        assert rec["key"] == "http:https://h/r.fq.gz:7" and rec["etag"] == "1-2-3"

    def test_head_refused_uses_ranged_get(self, net):
        fake = net({"https://h/r.fq.gz": [
            (405, {}, b""), (206, {"Content-Range": "bytes 0-0/1234"}, b"x")]})
        rec = reg.probe("https://h/r.fq.gz")
        assert rec["size"] == 1234
        method, _, headers = fake.seen[1]
        assert method == "GET" and headers.get("Range") == "bytes=0-0"

    def test_dropped_response_is_retried(self, net):
        # IncompleteRead is an http.client.HTTPException, not an OSError
        import http.client
        net({"https://www.ebi.ac.uk/": [http.client.IncompleteRead(b"run_"), (200, {}, ENA_ROW)]})
        assert reg.probe("SRR1")["method"] == "ena-filereport"

    def test_dropped_responses_give_up_cleanly(self, net):
        import http.client
        net({"https://www.ebi.ac.uk/": [http.client.IncompleteRead(b"")],
             "https://eutils.ncbi.nlm.nih.gov/": [http.client.BadStatusLine("x")]})
        with pytest.raises(RegistrationError, match="could not reach"):
            reg.probe("SRR1")

    def test_ranged_get_of_unknown_total_has_no_size(self, net):
        net({"https://h/r.fq.gz": [
            (405, {}, b""), (206, {"Content-Range": "bytes 0-0/*", "Content-Length": "1"}, b"x")]})
        rec = reg.probe("https://h/r.fq.gz")
        assert rec["size"] is None and rec["key"] == "http:https://h/r.fq.gz:unknown"

    def test_http_404(self, net):
        net({"https://h/": [(404, {}, b"")]})
        with pytest.raises(RegistrationError, match="HTTP 404"):
            reg.probe("https://h/gone.fq.gz")


def test_sheet_rows_collapse_genomes():
    import pandas as pd
    df = pd.DataFrame({"Sample_ID": ["a", "a", "b"], "Read_files": ["SRR1"] * 2 + ["SRR2"],
                       "Read_layout": ["PE", "PE", "SE"], "Genome": ["G1", "G2", "G1"]})
    assert sorted(reg.sheet_rows(df)) == [("a", "SRR1", "PE"), ("b", "SRR2", "SE")]


# --- tier-2 content hashing of local inputs -------------------------------------------

class TestContentHash:
    def test_key_is_the_content(self, tmp_path):
        f = tmp_path / "a" / "reads.fq.gz"
        f.parent.mkdir()
        f.write_bytes(b"@r\nACGT\n+\nIIII\n")
        moved = tmp_path / "b" / "elsewhere.fq.gz"
        moved.parent.mkdir()
        moved.write_bytes(f.read_bytes())
        u, _ = register([("a", str(f), "SE"), ("b", str(moved), "SE")], tmp_path / "o")
        assert u["a"] == u["b"]                    # same data, any path
        rec = manifest(tmp_path / "o")["sources"][str(f.resolve())]
        assert rec["hash_algorithm"] == "blake2b"
        assert rec["key"] == f"local:blake2b:{rec['content_hash']}"
        import hashlib
        assert rec["content_hash"] == hashlib.blake2b(f.read_bytes(), digest_size=32).hexdigest()

    def test_files_with_the_same_content_are_named(self, tmp_path):
        """A FASTQ given under a second name shares its UID: a note says so,
        every run; a file given twice under one name gets none."""
        f, g = tmp_path / "a.fq", tmp_path / "b.fq"
        f.write_text("@r\nACGT\n+\nIIII\n")
        g.write_text(f.read_text())
        _, notes = register([("a", str(f), "SE"), ("b", str(g), "SE")], tmp_path / "o")
        hit = [n for n in notes if "same content" in n]
        assert len(hit) == 1 and str(f.resolve()) in hit[0] and str(g.resolve()) in hit[0]
        _, notes = register([("a", str(f), "SE"), ("b", str(g), "SE")], tmp_path / "o")
        assert any("same content" in n for n in notes)
        _, notes = register([("a", str(f), "SE"), ("b", str(f), "SE")], tmp_path / "p")
        assert not any("same content" in n for n in notes)

    def test_same_size_new_content_gets_a_new_uid(self, tmp_path):
        f = tmp_path / "r.fq"
        f.write_text("ACGT")
        u, _ = register([("a", str(f), "SE")], tmp_path)
        st = f.stat()
        f.write_text("TTTT")
        os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
        u2, notes = register([("a", str(f), "SE")], tmp_path)
        assert u2 != u
        assert any("has new content" in n for n in notes)
        assert any("new UID" in n for n in notes)

    def test_rewrite_within_the_second_is_hashed_again(self, tmp_path):
        """Times are compared in nanoseconds: new content of the same size
        written within the second the file was registered in is seen."""
        f = tmp_path / "r.fq"
        f.write_text("ACGT")
        os.utime(f, ns=(5 * 10**9, 5 * 10**9 + 100))
        u, _ = register([("a", str(f), "SE")], tmp_path)
        f.write_text("TTTT")
        os.utime(f, ns=(5 * 10**9, 5 * 10**9 + 200))
        u2, _ = register([("a", str(f), "SE")], tmp_path)
        assert u2 != u

    def test_unchanged_file_is_not_read_again(self, tmp_path, monkeypatch):
        f = tmp_path / "r.fq"
        f.write_text("x")
        register([("a", str(f), "SE")], tmp_path)
        monkeypatch.setattr(reg, "hash_file", lambda p: pytest.fail("hashed again"))
        u, notes = register([("renamed", str(f), "SE")], tmp_path)
        assert notes == []

    def test_moved_mtime_reads_it_again(self, tmp_path, monkeypatch):
        f = tmp_path / "r.fq"
        f.write_text("x")
        register([("a", str(f), "SE")], tmp_path)
        seen = []
        real = reg.hash_file
        monkeypatch.setattr(reg, "hash_file", lambda p: seen.append(p) or real(p))
        os.utime(f, (5, 5))
        register([("a", str(f), "SE")], tmp_path)
        assert seen == [str(f.resolve())]

    def test_switching_hashing_rekeys(self, tmp_path):
        f = tmp_path / "r.fq"
        f.write_text("x")
        off, _ = register([("a", str(f), "SE")], tmp_path, hash_local=False)
        on, notes = register([("a", str(f), "SE")], tmp_path)
        assert on != off and any("new UID" in n for n in notes)
        assert "content_hash" in manifest(tmp_path)["sources"][str(f.resolve())]

    def test_every_mode_hashes_without_the_network(self, tmp_path):
        f = tmp_path / "r.fq"
        f.write_text("x")
        on, _ = register([("a", str(f), "SE")], tmp_path / "on")
        off, _ = register([("a", str(f), "SE")], tmp_path / "off", mode="off")
        offline, _ = register([("a", str(f), "SE")], tmp_path / "x", mode="offline")
        assert on == off == offline

    def test_cluster_jobs_do_not_hash(self, tmp_path, monkeypatch):
        f = tmp_path / "r.fq"
        f.write_text("x")
        main, _ = register([("a", str(f), "SE")], tmp_path)
        monkeypatch.setattr(reg, "hash_file", lambda p: pytest.fail("a job hashed"))
        # a sample the manifest lacks, on a file it holds: the stored key is used
        job, _ = register([("a", str(f), "SE"), ("b", str(f), "SE")], tmp_path, write=False)
        assert job == {"a": main["a"], "b": main["a"]}

    def test_large_batch_is_announced(self, tmp_path, monkeypatch):
        monkeypatch.setattr(reg, "HASH_NOTE_BYTES", 3)
        f = tmp_path / "r.fq"
        f.write_text("ACGT")
        said = []
        register([("a", str(f), "SE")], tmp_path, log=said.append)
        assert said and "Hashing 1 local input" in said[0]

    def test_unreadable_file(self, tmp_path, monkeypatch):
        f = tmp_path / "r.fq"
        f.write_text("x")

        def denied(p):
            raise PermissionError(13, "Permission denied")
        monkeypatch.setattr(reg, "hash_file", denied)
        with pytest.raises(RegistrationError, match="could not be read"):
            register([("a", str(f), "SE")], tmp_path)

    @pytest.mark.parametrize("value,expected", [
        (None, True), (True, True), (False, False), ("off", False), ("yes", True)])
    def test_setting(self, value, expected):
        cfg = {} if value is None else {"hash_local_inputs": value}
        assert reg.hash_setting(cfg) is expected

    def test_bad_setting(self):
        with pytest.raises(RegistrationError, match="hash_local_inputs"):
            reg.hash_setting({"hash_local_inputs": "sometimes"})


# --- a changed uid_prefix_length renames the UID tree -----------------------------------

def _tree_with_link(out, uid):
    """A cached BAM for uid and a results link into it, as dispatch_final_bam makes."""
    bam = out / "sample_cache" / uid / "tabc" / "G" / "adef" / "final.bam"
    bam.parent.mkdir(parents=True)
    bam.write_text("bam")
    link = out / "ChIP" / "mapped" / "final__a__G.bam"
    link.parent.mkdir(parents=True)
    link.symlink_to(os.path.relpath(bam, link.parent))
    return link


class TestPrefixRename:
    def test_raise_and_lower(self, tmp_path):
        out, wd = tmp_path / "out", tmp_path / "wd"
        wd.mkdir()
        p = fake_probe(SRA)
        u8, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=wd)
        link = _tree_with_link(out, u8["a"])
        os.utime(link, ns=(10**9, 10**9), follow_symlinks=False)
        u12, notes = register([("a", "SRR1", "PE")], out, prefix=12, probe_fn=p, workdir=wd)
        assert u12["a"].startswith(u8["a"]) and len(u12["a"]) == 13
        assert not (out / "sample_cache" / u8["a"]).exists()
        assert link.read_text() == "bam"            # the link follows
        assert u12["a"] in os.readlink(link)
        assert os.lstat(link).st_mtime_ns == 10**9   # with its own time
        assert any("renamed 1 folder(s)" in n for n in notes)
        m = manifest(out)
        assert m["uid_prefix_length"] == 12 and m["samples"]["a"]["uid"] == u12["a"]
        assert m["former_uids"] == {u12["a"]: [u8["a"]]}
        # and back
        back, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=wd)
        assert back == u8 and link.read_text() == "bam"
        assert manifest(out)["former_uids"] == {u8["a"]: [u12["a"]]}

    def test_samples_not_in_the_sheet_are_renamed_too(self, tmp_path):
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        register([("b", "SRR2", "PE")], out, prefix=10, probe_fn=p, workdir=tmp_path)
        assert os.listdir(out / "sample_cache") == [manifest(out)["samples"]["a"]["uid"]]

    def test_uid_samples_follow(self, tmp_path):
        import sample_cache
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        sample_cache.record_digests(str(out), {}, {old["a"]: ["a"]})
        new, _ = register([("a", "SRR1", "PE")], out, prefix=9, probe_fn=p, workdir=tmp_path)
        assert manifest(out)["uid_samples"] == {new["a"]: ["a"]}

    def test_refused_while_a_run_holds_a_lock(self, tmp_path):
        out, wd = tmp_path / "out", tmp_path / "wd"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=wd)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        (wd / ".snakemake" / "locks").mkdir(parents=True)
        (wd / ".snakemake" / "locks" / "0.input.lock").write_text(str(out / "x"))
        with pytest.raises(RegistrationError, match="holds a lock"):
            register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=wd)
        assert (out / "sample_cache" / old["a"]).is_dir()
        assert manifest(out)["uid_prefix_length"] == 8

    def test_refused_while_another_workdir_holds_a_lock(self, tmp_path):
        """A run on the same output directory from another working directory
        (installed epicc runs from the caller's) is seen through workdirs."""
        out, wd, other = tmp_path / "out", tmp_path / "wd", tmp_path / "other"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=other)
        assert manifest(out)["workdirs"] == [str(other)]
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        (other / ".snakemake" / "locks").mkdir(parents=True)
        (other / ".snakemake" / "locks" / "0.input.lock").write_text(str(out / "x"))
        with pytest.raises(RegistrationError, match=f"lock in {other}"):
            register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=wd)
        assert (out / "sample_cache" / old["a"]).is_dir()

    def test_dry_runs_record_no_workdir(self, tmp_path):
        out = tmp_path / "out"
        register([("a", "SRR1", "PE")], out, probe_fn=fake_probe(SRA),
                 workdir=tmp_path, rename=False)
        assert "workdirs" not in manifest(out)

    def test_refused_when_both_folders_exist(self, tmp_path):
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        digest = manifest(out)["samples"]["a"]["digest"]
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        (out / "sample_cache" / ("s" + digest[:10])).mkdir()
        with pytest.raises(RegistrationError, match="Both the old and the new folder"):
            register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=tmp_path)
        assert manifest(out)["uid_prefix_length"] == 8

    def test_a_stopped_rename_finishes_next_time(self, tmp_path):
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], out,
                          probe_fn=p, workdir=tmp_path)
        m = manifest(out)
        for sid in "ab":
            (out / "sample_cache" / old[sid]).mkdir(parents=True, exist_ok=True)
        # as if stopped after renaming a's folder, before the manifest was written
        (out / "sample_cache" / old["a"]).rename(
            out / "sample_cache" / ("s" + m["samples"]["a"]["digest"][:10]))
        new, _ = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], out, prefix=10,
                          probe_fn=p, workdir=tmp_path)
        assert sorted(os.listdir(out / "sample_cache")) == sorted(new.values())

    def test_a_sample_id_given_other_inputs_keeps_both_folders(self, tmp_path):
        """Two sheets in one output directory derive one Sample_ID from
        different inputs: the manifest holds only the last, but the other
        sheet's folder is renamed too (every digest given is recorded)."""
        out = tmp_path / "out"
        p = fake_probe(SRA)
        first, _ = register([("X", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        second, _ = register([("X", "SRR2", "PE")], out, probe_fn=p, workdir=tmp_path)
        for uid in (first["X"], second["X"]):
            (out / "sample_cache" / uid).mkdir(parents=True)
        _, notes = register([("X", "SRR2", "PE")], out, prefix=10, probe_fn=p,
                            workdir=tmp_path)
        assert not any("match no input" in n for n in notes)
        assert sorted(os.listdir(out / "sample_cache")) == sorted(
            "s" + d[:10] for d in manifest(out)["sample_digests"])
        # the first sheet's next run finds its folder under the new name
        again, _ = register([("X", "SRR1", "PE")], out, prefix=10, probe_fn=p,
                            workdir=tmp_path)
        assert again["X"].startswith(first["X"]) and len(again["X"]) == 11
        assert (out / "sample_cache" / again["X"]).is_dir()

    def _stop_after_one_folder(self, monkeypatch):
        import uid_rename
        real = os.rename
        calls = []

        def rename(src, dst):
            if "sample_cache" in str(src) and calls:
                raise KeyboardInterrupt
            calls.append(src)
            real(src, dst)
        monkeypatch.setattr(uid_rename.os, "rename", rename)
        return lambda: monkeypatch.setattr(uid_rename.os, "rename", real)

    @pytest.mark.parametrize("then", [8, 10, 12])
    def test_a_stopped_rename_is_finished_undone_or_carried_on(self, tmp_path, monkeypatch, then):
        """Stopped after one of two folders: the next run, whatever length it
        asks for, leaves every folder under that length, with its link."""
        out = tmp_path / "out"
        p = fake_probe(SRA)
        sheet = [("a", "SRR1", "PE"), ("b", "SRR2", "PE")]
        old, _ = register(sheet, out, probe_fn=p, workdir=tmp_path)
        links = {}
        for sid in "ab":
            bam = out / "sample_cache" / old[sid] / "t1" / "final.bam"
            bam.parent.mkdir(parents=True)
            bam.write_text(sid)
            links[sid] = out / "ChIP" / f"final__{sid}.bam"
            links[sid].parent.mkdir(exist_ok=True)
            links[sid].symlink_to(os.path.relpath(bam, links[sid].parent))
        restore = self._stop_after_one_folder(monkeypatch)
        with pytest.raises(KeyboardInterrupt):
            register(sheet, out, prefix=10, probe_fn=p, workdir=tmp_path)
        restore()
        m = manifest(out)
        assert m["renaming"]["from"] == [8] and m["renaming"]["to"] == 10
        assert m["uid_prefix_length"] == 8
        uids, notes = register(sheet, out, prefix=then, probe_fn=p, workdir=tmp_path)
        assert sorted(os.listdir(out / "sample_cache")) == sorted(uids.values())
        assert all(len(u) == then + 1 for u in uids.values())
        assert {sid: links[sid].read_text() for sid in "ab"} == {"a": "a", "b": "b"}
        m = manifest(out)
        assert "renaming" not in m and m["uid_prefix_length"] == then

    @pytest.mark.parametrize("then", [10, 12])
    def test_a_stopped_rename_for_a_collision_is_taken_up(self, tmp_path, monkeypatch, then):
        """The usual rename: a new sample collides under the old length, the
        length is raised, and the rename is stopped. The manifest it left
        holds the new sample, whose digest has no folder under the old
        length and must not be planned from it."""
        import uid_rename
        monkeypatch.setattr(reg, "sample_digest",
                            lambda keys: "SAMEPREF" + keys[0][0][-1] + "XXXXX")
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        sheet = [("a", "SRR1", "PE"), ("b", "SRR2", "PE")]
        with pytest.raises(RegistrationError):
            register(sheet, out, probe_fn=p, workdir=tmp_path)

        real = uid_rename.relink

        def stop(*args, dry=False, **kw):
            if dry:                        # the check before anything changes
                return real(*args, dry=dry, **kw)
            raise KeyboardInterrupt
        monkeypatch.setattr(uid_rename, "relink", stop)
        with pytest.raises(KeyboardInterrupt):
            register(sheet, out, prefix=10, probe_fn=p, workdir=tmp_path)
        monkeypatch.setattr(uid_rename, "relink", real)
        assert "renaming" in manifest(out)
        uids, _ = register(sheet, out, prefix=then, probe_fn=p, workdir=tmp_path)
        assert os.listdir(out / "sample_cache") == [uids["a"]]
        assert "renaming" not in manifest(out)

    def test_a_dry_run_after_a_stopped_rename_changes_nothing(self, tmp_path, monkeypatch):
        out = tmp_path / "out"
        p = fake_probe(SRA)
        sheet = [("a", "SRR1", "PE"), ("b", "SRR2", "PE")]
        old, _ = register(sheet, out, probe_fn=p, workdir=tmp_path)
        for sid in "ab":
            (out / "sample_cache" / old[sid]).mkdir(parents=True)
        restore = self._stop_after_one_folder(monkeypatch)
        with pytest.raises(KeyboardInterrupt):
            register(sheet, out, prefix=10, probe_fn=p, workdir=tmp_path)
        restore()
        before = sorted(os.listdir(out / "sample_cache"))
        text = (out / ".epicc" / "manifest.json").read_text()
        _, notes = register(sheet, out, prefix=8, probe_fn=p, workdir=tmp_path, rename=False)
        assert any("stopped part-way" in n for n in notes)
        assert sorted(os.listdir(out / "sample_cache")) == before
        assert (out / ".epicc" / "manifest.json").read_text() == text

    def test_refused_while_another_run_is_planning(self, tmp_path):
        """A run that registered but holds no Snakemake lock yet (still
        building its DAG) leaves a marker that stops a rename; a marker of a
        process that is gone is cleared."""
        import subprocess
        import uid_rename
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        runs = out / ".epicc" / "runs"
        assert (runs / f"{os.uname().nodename}@{os.getpid()}").exists()   # its own
        live = subprocess.Popen(["sleep", "30"])
        try:
            (runs / f"{os.uname().nodename}@{live.pid}").write_text("{}")
            with pytest.raises(RegistrationError, match="still be planning"):
                register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=tmp_path)
            assert (out / "sample_cache" / old["a"]).is_dir()
        finally:
            live.kill()
            live.wait()
        register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=tmp_path)
        assert not (runs / f"{os.uname().nodename}@{live.pid}").exists()
        (runs / f"another-node@{os.getpid()}").write_text("{}")
        with pytest.raises(RegistrationError, match="another-node"):
            register([("a", "SRR1", "PE")], out, prefix=8, probe_fn=p, workdir=tmp_path)
        assert uid_rename.live_runs(str(out)) == [str(runs / f"another-node@{os.getpid()}")]
        old_marker = runs / f"another-node@{os.getpid()}"
        stale = time.time() - uid_rename.PLANNING_SECONDS - 60
        os.utime(old_marker, (stale, stale))
        assert uid_rename.live_runs(str(out)) == []

    def test_a_marker_under_a_reused_pid_is_written_again(self, tmp_path):
        """A killed run's marker whose PID this process now has: the marker
        is this run's, so its time is now and another host counts it."""
        import uid_rename
        out = tmp_path / "out"
        runs = out / ".epicc" / "runs"
        runs.mkdir(parents=True)
        mine = runs / f"{os.uname().nodename}@{os.getpid()}"
        mine.write_text('{"started": "a day ago"}')
        stale = time.time() - uid_rename.PLANNING_SECONDS - 60
        os.utime(mine, (stale, stale))
        register([("a", "SRR1", "PE")], out, probe_fn=fake_probe(SRA), workdir=tmp_path)
        assert time.time() - mine.stat().st_mtime < 60
        assert json.loads(mine.read_text())["pid"] == os.getpid()
        assert str(mine) in uid_rename._MARKED

    def test_dry_runs_only_report_the_rename(self, tmp_path):
        out, wd = tmp_path / "out", tmp_path / "wd"
        (wd / ".snakemake" / "locks").mkdir(parents=True)
        (wd / ".snakemake" / "locks" / "0.input.lock").write_text(str(out / "x"))   # a live run
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=wd)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        dry, notes = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], out, prefix=10,
                              probe_fn=p, workdir=wd, rename=False)
        assert dry["a"] == old["a"] and len(dry["b"]) == 9       # the current names
        assert any("renames 1 folder(s)" in n and "current names" in n for n in notes)
        m = manifest(out)
        assert m["uid_prefix_length"] == 8 and "b" in m["samples"]   # probes kept
        assert os.listdir(out / "sample_cache") == [old["a"]]
        # the real run then renames
        (wd / ".snakemake" / "locks" / "0.input.lock").unlink()
        new, _ = register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p, workdir=wd)
        assert os.listdir(out / "sample_cache") == [new["a"]]

    def test_dry_run_with_colliding_current_names(self, tmp_path, monkeypatch):
        monkeypatch.setattr(reg, "sample_digest", lambda keys: "SAMEPREFIX" + keys[0][0][-1])
        out = tmp_path / "out"
        p = fake_probe(SRA)
        register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        before = (out / ".epicc" / "manifest.json").read_text()
        dry, notes = register([("a", "SRR1", "PE"), ("b", "SRR2", "PE")], out, prefix=11,
                              probe_fn=p, workdir=tmp_path, rename=False)
        assert dry == {"a": "sSAMEPREFIX1", "b": "sSAMEPREFIX2"}
        assert any("current ones collide" in n for n in notes)
        assert (out / ".epicc" / "manifest.json").read_text() == before

    def test_cluster_jobs_never_rename(self, tmp_path):
        out = tmp_path / "out"
        p = fake_probe(SRA)
        old, _ = register([("a", "SRR1", "PE")], out, probe_fn=p, workdir=tmp_path)
        (out / "sample_cache" / old["a"]).mkdir(parents=True)
        job, _ = register([("a", "SRR1", "PE")], out, prefix=10, probe_fn=p,
                          workdir=tmp_path, write=False)
        assert len(job["a"]) == 11
        assert os.listdir(out / "sample_cache") == [old["a"]]
