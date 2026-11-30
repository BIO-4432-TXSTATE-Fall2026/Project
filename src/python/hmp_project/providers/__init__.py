"""Providers download remote objects as-is. They do no preprocessing."""

from hmp_project.providers.base import Provider, RemoteObject
from hmp_project.providers.http import HTTPProvider
from hmp_project.providers.s3 import S3Provider

__all__ = ["HTTPProvider", "Provider", "RemoteObject", "S3Provider"]
