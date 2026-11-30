from __future__ import annotations

import threading
from email.utils import formatdate
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from hmp_project.providers import HTTPProvider

FILES = {
    "all/GCF/000/009/505/GCF_000009505.1_ASM1/GCF_000009505.1_ASM1_genomic.fna.gz": b"0123456789",
    "all/GCF/000/009/505/GCF_000009505.1_ASM1/md5checksums.txt": b"abc  ./x\n",
    "all/GCF/000/009/505/GCF_000009505.10_ASM2/GCF_000009505.10_ASM2_genomic.fna.gz": b"other",
    "all/GCF/000/009/506/GCF_000009506.1_ASM3/file with space.txt": b"spaced",
}
MODIFIED = formatdate(1_600_000_000, usegmt=True)


class Handler(BaseHTTPRequestHandler):
    def _index(self, path: str) -> bytes | None:
        names = {
            key[len(path) :].split("/")[0] + ("/" if "/" in key[len(path) :] else "")
            for key in FILES
            if key.startswith(path)
        }
        if not names:
            return None
        links = "".join(f'<a href="{n.replace(" ", "%20")}">{n}</a>\n' for n in sorted(names))
        return (
            '<pre><a href="?C=N;O=D">Name</a> <a href="/parent/">Parent Directory</a>\n'
            f'{links}<a href="https://example.org/policy">Policy</a></pre>'
        ).encode()

    def _respond(self, send_body: bool) -> None:
        if "retry" in self.path:
            self.send_error(404)
            return
        path = self.path.lstrip("/")
        if path.endswith("/") or not path:
            body = self._index(path)
        else:
            body = FILES.get(path.replace("%20", " "))
        if body is None:
            self.send_error(404)
            return
        status = 200
        if (spec := self.headers.get("Range")) and spec.startswith("bytes="):
            start, _, end = spec[6:].partition("-")
            body = body[int(start) : int(end) + 1 if end else None]
            status = 206
        self.send_response(status)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Last-Modified", MODIFIED)
        self.end_headers()
        if send_body:
            self.wfile.write(body)

    def do_GET(self) -> None:
        self._respond(True)

    def do_HEAD(self) -> None:
        self._respond(False)

    def log_message(self, *args) -> None:
        pass


@pytest.fixture
def provider():
    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield HTTPProvider(f"http://127.0.0.1:{server.server_port}/", retries=0)
    server.shutdown()
    server.server_close()


def test_listing_a_partial_name_descends_into_matching_directories_only(provider):
    objects = list(provider.list_objects("all/GCF/000/009/505/GCF_000009505.1_"))

    assert [obj.key for obj in objects] == [
        "all/GCF/000/009/505/GCF_000009505.1_ASM1/GCF_000009505.1_ASM1_genomic.fna.gz",
        "all/GCF/000/009/505/GCF_000009505.1_ASM1/md5checksums.txt",
    ]
    assert objects[0].size == 10
    assert objects[0].last_modified.timestamp() == 1_600_000_000


def test_listing_a_missing_directory_is_empty(provider):
    assert list(provider.list_objects("all/GCF/999/999/999/GCF_999999999.1_")) == []


def test_names_with_spaces_round_trip(provider):
    [obj] = provider.list_objects("all/GCF/000/009/506/")

    assert obj.key.endswith("file with space.txt")
    assert obj.size == 6


def test_download_and_range_write_the_bytes(tmp_path, provider):
    [genome, _] = provider.list_objects("all/GCF/000/009/505/GCF_000009505.1_")

    provider.download(genome, tmp_path / "a/whole")
    provider.download_range(genome, 2, 5, tmp_path / "a/part")

    assert (tmp_path / "a/whole").read_bytes() == b"0123456789"
    assert (tmp_path / "a/part").read_bytes() == b"234"
    assert not list((tmp_path / "a").glob(".*.part"))


def test_open_stream_resumes_from_an_offset(provider):
    [genome, _] = provider.list_objects("all/GCF/000/009/505/GCF_000009505.1_")

    with provider.open_stream(genome, start=7) as stream:
        assert stream.read() == b"789"


def test_uri_and_describe_name_the_server(provider):
    assert provider.uri("all/x").endswith("/all/x")
    assert provider.describe()["type"] == "http"
