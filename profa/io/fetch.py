"""Fetch structures by identifier from RCSB PDB and the AlphaFold Protein Structure Database."""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.request
from typing import Tuple

PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
UNIPROT_ID = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
TIMEOUT_S = 30
USER_AGENT = "ProFA/1.0 (local)"


class FetchError(RuntimeError):
    """Raised when a structure cannot be downloaded."""


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT_S) as resp:
            return resp.read()
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise FetchError(f"Not found: {url}") from exc
        raise FetchError(f"Download failed ({exc.code}) for {url}") from exc
    except urllib.error.URLError as exc:
        raise FetchError(f"Could not reach {url}: {exc.reason}") from exc


def fetch_pdb(pdb_id: str) -> Tuple[bytes, str]:
    """mmCIF coordinates of a PDB entry from files.rcsb.org."""
    pdb_id = pdb_id.strip().upper()
    if not PDB_ID.match(pdb_id):
        raise FetchError(f"'{pdb_id}' is not a valid four-character PDB ID.")
    return _get(f"https://files.rcsb.org/download/{pdb_id}.cif"), f"{pdb_id}.cif"


def fetch_alphafold(uniprot: str) -> Tuple[bytes, str]:
    """mmCIF of the AlphaFold DB model for a UniProt accession (first prediction listed)."""
    acc = uniprot.strip().upper()
    if not UNIPROT_ID.match(acc):
        raise FetchError(f"'{acc}' is not a valid UniProt accession.")
    entries = json.loads(_get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"))
    if not entries:
        raise FetchError(f"AlphaFold DB has no model for {acc}.")
    entry = entries[0]
    url = entry.get("cifUrl") or entry.get("pdbUrl")
    if not url:
        raise FetchError(f"AlphaFold DB returned no coordinate file for {acc}.")
    name = url.rsplit("/", 1)[-1]
    return _get(url), name


def fetch_by_id(identifier: str) -> Tuple[bytes, str, str]:
    """Fetch a PDB ID or UniProt accession; returns (data, filename, source)."""
    ident = identifier.strip()
    if PDB_ID.match(ident):
        data, name = fetch_pdb(ident)
        return data, name, "rcsb"
    if UNIPROT_ID.match(ident.upper()):
        data, name = fetch_alphafold(ident)
        return data, name, "alphafold"
    raise FetchError("Enter a four-character PDB ID (for example 1J7W) or a UniProt accession (for example P69905).")


def fetch_alphafold_pae(uniprot: str) -> bytes:
    """Predicted aligned error (JSON) of the AlphaFold DB model for a UniProt accession."""
    acc = uniprot.strip().upper()
    entries = json.loads(_get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"))
    url = entries[0].get("paeDocUrl") if entries else None
    if not url:
        raise FetchError(f"AlphaFold DB lists no PAE file for {acc}.")
    return _get(url)
