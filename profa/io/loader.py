"""
Structure input for ProFA version 1.

Reads legacy PDB and PDBx/mmCIF files, plain or gzip-compressed, into a
Biopython structure that the analysis modules share. Legacy PDB files keep
their original text so that record-level validation and exact-column exports
still work; mmCIF files are read with Biopython's MMCIFParser, which has no
atom-count or chain-ID width limits.
"""

from __future__ import annotations

import gzip
import io
import logging
import re
import warnings
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.PDBExceptions import PDBConstructionWarning

from profa.io.validation import validate_pdb_file

warnings.simplefilter("ignore", PDBConstructionWarning)
logger = logging.getLogger(__name__)

SUPPORTED_EXTENSIONS = ["pdb", "ent", "cif", "mmcif", "gz"]


@dataclass
class LoadedStructure:
    """One parsed input file, before any model is chosen."""
    name: str                       # file name or ID shown to the user
    fmt: str                        # 'pdb' or 'mmcif'
    text: str                       # decompressed file text
    structure: Any                  # Bio.PDB Structure (all models)
    metadata: Dict[str, Any]
    validation: Dict[str, Any]
    source: str = "upload"          # 'upload', 'rcsb', 'alphafold' or 'example'
    warnings: List[str] = field(default_factory=list)

    @property
    def model_count(self) -> int:
        return len(self.structure)


class StructureLoadError(ValueError):
    """Raised when a file cannot be read as a protein structure."""


def decompress(data: bytes) -> bytes:
    """Return gzip-decompressed bytes when the data is gzip, else the data itself."""
    if data[:2] == b"\x1f\x8b":
        return gzip.decompress(data)
    return data


def detect_format(text: str, filename: str = "") -> str:
    """'mmcif' for PDBx/mmCIF content, otherwise 'pdb'."""
    name = filename.lower()
    for ext in (".gz",):
        if name.endswith(ext):
            name = name[: -len(ext)]
    if name.endswith((".cif", ".mmcif")):
        return "mmcif"
    if name.endswith((".pdb", ".ent")):
        return "pdb"
    head = text.lstrip()[:2000]
    if head.startswith("data_") or "\n_atom_site." in text[:200000] or "loop_" in head:
        return "mmcif"
    return "pdb"


def _first(d: Dict[str, Any], *keys: str) -> Optional[str]:
    for key in keys:
        value = d.get(key)
        if isinstance(value, list):
            value = value[0] if value else None
        if value not in (None, "?", "."):
            return str(value)
    return None


def mmcif_metadata(text: str) -> Dict[str, Any]:
    """Header information from an mmCIF file, in the same keys as the PDB header reader."""
    d = MMCIF2Dict(io.StringIO(text))
    resolution = _first(d, "_refine.ls_d_res_high", "_em_3d_reconstruction.resolution",
                        "_reflns.d_resolution_high")
    try:
        resolution = float(resolution) if resolution is not None else None
    except ValueError:
        resolution = None
    method = _first(d, "_exptl.method") or "Unknown"
    if method == "Unknown" and _first(d, "_ma_model_list.model_type", "_ma_qa_metric.name"):
        method = "Predicted model"
    return {
        "structure_id": (_first(d, "_entry.id") or "Unknown").upper(),
        "resolution": resolution,
        "experimental_method": method,
        "deposition_date": _first(d, "_pdbx_database_status.recvd_initial_deposition_date"),
        "title": _first(d, "_struct.title") or "Unknown",
        "organism": _first(d, "_entity_src_gen.pdbx_gene_src_scientific_name",
                           "_entity_src_nat.pdbx_organism_scientific",
                           "_pdbx_entity_src_syn.organism_scientific") or "Unknown",
    }


def pdb_metadata(text: str) -> Dict[str, Any]:
    """Header information from a legacy PDB file (same rules as the current build)."""
    data = {"structure_id": "Unknown", "resolution": None, "experimental_method": "Unknown",
            "deposition_date": None, "title": "Unknown", "organism": "Unknown"}
    for line in text.split("\n"):
        if line.startswith("HEADER"):
            if len(line) >= 66:
                data["structure_id"] = line[62:66].strip() or "Unknown"
            if len(line) > 59:
                data["deposition_date"] = line[50:59].strip()
        elif line.startswith("TITLE"):
            title = line[10:].strip()
            data["title"] = title if data["title"] == "Unknown" else data["title"] + " " + title
        elif line.startswith("EXPDTA"):
            data["experimental_method"] = line[10:].strip()
        elif line.startswith("REMARK   2 RESOLUTION"):
            m = re.search(r"(\d+\.\d+)", line)
            if m:
                data["resolution"] = float(m.group(1))
        elif line.startswith("SOURCE") and "ORGANISM_SCIENTIFIC" in line:
            m = re.search(r"ORGANISM_SCIENTIFIC:\s*([^;]+)", line)
            if m:
                data["organism"] = m.group(1).strip()
    return data


def _validate_mmcif(text: str) -> Dict[str, Any]:
    errors: List[str] = []
    if "_atom_site." not in text:
        errors.append("No _atom_site category found; the file contains no coordinates.")
    return {"valid": not errors, "errors": errors, "warnings": [],
            "atom_count": text.count("\nATOM ") + text.count("\nHETATM ")}


def load_structure(data: bytes, filename: str = "", source: str = "upload") -> LoadedStructure:
    """Read a PDB or mmCIF file (optionally gzipped) into a LoadedStructure."""
    try:
        text = decompress(data).decode("utf-8", errors="replace")
    except OSError as exc:
        raise StructureLoadError(f"Could not decompress the file: {exc}") from exc
    if not text.strip():
        raise StructureLoadError("The file is empty.")

    fmt = detect_format(text, filename)
    if fmt == "pdb":
        validation = validate_pdb_file(text)
        if not validation["valid"]:
            raise StructureLoadError("; ".join(validation["errors"]) or "Invalid PDB file.")
        structure = PDBParser(QUIET=True).get_structure("structure", io.StringIO(text))
        metadata = pdb_metadata(text)
    else:
        validation = _validate_mmcif(text)
        if not validation["valid"]:
            raise StructureLoadError("; ".join(validation["errors"]))
        try:
            structure = MMCIFParser(QUIET=True).get_structure("structure", io.StringIO(text))
            metadata = mmcif_metadata(text)
        except Exception as exc:  # malformed CIF
            raise StructureLoadError(f"Could not read the mmCIF file: {exc}") from exc

    if len(structure) == 0:
        raise StructureLoadError("No models found in the structure.")

    name = filename or metadata.get("structure_id", "structure")
    if metadata.get("structure_id") in (None, "Unknown"):
        stem = re.sub(r"\.(pdb|ent|cif|mmcif)(\.gz)?$", "", filename, flags=re.I)
        metadata["structure_id"] = stem or "Unknown"
    logger.info("Loaded %s (%s, %d models)", name, fmt, len(structure))
    return LoadedStructure(name=name, fmt=fmt, text=text, structure=structure,
                           metadata=metadata, validation=validation, source=source)
