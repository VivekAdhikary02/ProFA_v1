"""Streamlit wrapper of the bundled Mol* viewer component (profa/ui/components/molviewer)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, Optional

import streamlit.components.v1 as components

_COMPONENT = components.declare_component('profa_molviewer', path=str(Path(__file__).parent / 'components' / 'molviewer'))


def structure_key(text: str) -> str:
    return hashlib.sha1(text.encode('utf-8', 'ignore')).hexdigest()[:16]


def mol_viewer(structure_text: str, scene: Dict[str, Any], *, height: int = 560, dark: bool = False,
               keep_camera: bool = True, file_name: str = 'profa', key: Optional[str] = None,
               auto_spin: bool = False) -> Optional[Dict[str, Any]]:
    """Draw a MolViewSpec scene; returns the last click event ({chain_id, residue_id, residue_name, atom}) or None."""
    return _COMPONENT(structure=structure_text, structure_key=structure_key(structure_text), scene=scene,
                      height=height, dark=dark, keep_camera=keep_camera, file_name=file_name, key=key, default=None,
                      auto_spin=auto_spin)


def scene_for_download(scene: Dict[str, Any], url: str) -> str:
    """The scene as a MolViewSpec file that loads the structure from a real URL (for molstar.org/viewer)."""
    scene = {k: v for k, v in scene.items() if k != 'profa_labels'}   # in-app overlay only; the file keeps Mol*'s own labels
    return json.dumps(scene).replace('profa://structure', url)
