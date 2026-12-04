"""Command line interface. Specs and lockfiles in ``manifests/`` are only ever written here.

One module per subcommand, each exposing ``add_parser`` to register its arguments and
handler. :data:`SUBCOMMANDS` fixes the order they appear in ``--help``.
"""

from __future__ import annotations

import argparse

from hmp_project.cli import (
    alleles,
    assemblies,
    classify,
    convert,
    entropy,
    extract,
    figures,
    filter,
    genomes,
    genotype,
    ladder_design,
    loci,
    new,
    panel,
    samples,
    screen,
    screen_report,
    species,
    spike_check,
    spike_mix,
    split,
    strain_compare,
    strain_map,
    strain_mix,
    sync,
    taxa,
)

SUBCOMMANDS = (
    new,
    assemblies,
    sync,
    convert,
    extract,
    genomes,
    loci,
    genotype,
    screen,
    screen_report,
    taxa,
    species,
    panel,
    filter,
    alleles,
    spike_check,
    spike_mix,
    ladder_design,
    strain_map,
    strain_mix,
    strain_compare,
    samples,
    split,
    entropy,
    classify,
    figures,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="hmp_project")
    commands = parser.add_subparsers(dest="command", required=True)
    for subcommand in SUBCOMMANDS:
        subcommand.add_parser(commands)
    args = parser.parse_args(argv)
    args.handler(args)
    return 0


__all__ = ["SUBCOMMANDS", "main"]
