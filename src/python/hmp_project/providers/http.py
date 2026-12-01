from __future__ import annotations

import os
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from html.parser import HTMLParser
from pathlib import Path
from typing import Any, BinaryIO

from hmp_project.providers.base import Provider, RemoteObject

USER_AGENT = "hmp-project-data-sync"
RETRY_STATUSES = {429, 500, 502, 503, 504}
STAT_WORKERS = 4


class _Hrefs(HTMLParser):
    """The relative link targets of a web server's directory index."""

    def __init__(self) -> None:
        super().__init__()
        self.hrefs: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "a":
            return
        href = dict(attrs).get("href")
        # Sort links (?C=N), the parent link and absolute links are not entries.
        if href and not href.startswith(("?", "/", "#", ".")) and "://" not in href:
            self.hrefs.append(urllib.parse.unquote(href))


class HTTPProvider(Provider):
    """Reads files from a plain HTTPS server that serves directory indexes, such as
    NCBI's public FTP mirror. No account or credentials are involved.

    Keys are paths below ``base_url``. Listing a prefix reads the index of its parent
    directory, keeps the entries whose names start with the prefix's last component, and
    descends into the directories among them, so a prefix may end partway through a name.
    A file's size and modification time come from a ``HEAD`` request, since an index
    abbreviates sizes; a directory's files are requested concurrently. Servers of this kind
    send no ETag, so ``etag`` is whatever the
    server sends, or empty; datasets that need a checksum read it from the data.
    """

    def __init__(self, base_url: str, *, timeout: float = 60, retries: int = 6) -> None:
        self.base_url = base_url if base_url.endswith("/") else f"{base_url}/"
        self.timeout = timeout
        self.retries = retries

    def uri(self, key: str) -> str:
        return f"{self.base_url}{key}"

    def _open(self, key: str, *, method: str = "GET", start: int = 0, end: int | None = None):
        headers = {"User-Agent": USER_AGENT}
        if start or end is not None:
            headers["Range"] = f"bytes={start}-{'' if end is None else end - 1}"
        url = self.uri(urllib.parse.quote(key))
        for attempt in range(self.retries + 1):
            request = urllib.request.Request(url, headers=headers, method=method)
            try:
                return urllib.request.urlopen(request, timeout=self.timeout)
            except urllib.error.HTTPError as error:
                if error.code not in RETRY_STATUSES or attempt == self.retries:
                    raise
            except OSError:
                if attempt == self.retries:
                    raise
            time.sleep(2**attempt)
        raise AssertionError("unreachable")

    def _entries(self, directory: str) -> list[str]:
        try:
            with self._open(f"{directory}/" if directory else "") as response:
                page = response.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return []
            raise
        parser = _Hrefs()
        parser.feed(page)
        return parser.hrefs

    def stat(self, key: str) -> RemoteObject:
        """The size, ETag and modification time of the one file at ``key``. A server that
        sends no ``Last-Modified``, such as raw.githubusercontent.com, is recorded as
        modified at the Unix epoch.
        """
        with self._open(key, method="HEAD") as response:
            stamp = response.headers.get("Last-Modified")
            modified = (
                parsedate_to_datetime(stamp).astimezone(UTC)
                if stamp
                else datetime.fromtimestamp(0, UTC)
            )
            etag = (response.headers.get("ETag") or "").strip('"')
            return RemoteObject(key, int(response.headers["Content-Length"]), etag, modified)

    def list_objects(self, prefix: str) -> Iterator[RemoteObject]:
        directory, _, tail = prefix.rpartition("/")
        keys = []
        for name in self._entries(directory):
            if not name.startswith(tail):
                continue
            key = f"{directory}/{name}" if directory else name
            if name.endswith("/"):
                yield from self._stat_all(keys)
                keys = []
                yield from self.list_objects(key)
            else:
                keys.append(key)
        yield from self._stat_all(keys)

    def _stat_all(self, keys: list[str]) -> Iterator[RemoteObject]:
        """``stat`` of each key, in order, with the requests overlapped."""
        with ThreadPoolExecutor(max_workers=STAT_WORKERS) as pool:
            yield from pool.map(self.stat, keys)

    def download(self, obj: RemoteObject, dest: Path) -> None:
        self._write(self._open(obj.key), dest)

    def download_range(self, obj: RemoteObject, start: int, end: int, dest: Path) -> None:
        self._write(self._open(obj.key, start=start, end=end), dest)

    def open_stream(self, obj: RemoteObject, start: int = 0) -> BinaryIO:
        return self._open(obj.key, start=start)

    def _write(self, response, dest: Path) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        # Written beside dest and renamed, so an interrupted transfer leaves no truncated
        # file at dest.
        partial = dest.with_name(f".{dest.name}.part")
        with response, partial.open("wb") as f:
            shutil.copyfileobj(response, f, 1 << 20)
        os.replace(partial, dest)

    def describe(self) -> dict[str, Any]:
        return {"type": "http", "base_url": self.base_url}
