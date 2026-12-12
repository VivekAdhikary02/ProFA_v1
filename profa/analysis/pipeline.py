"""All per-structure analyses of version 1, run together so that the app, batch mode and the tests share one path."""

from __future__ import annotations

import logging
from typing import Any, Callable, Dict

from profa.analysis import (ca_geometry, cbeta, contacts, flexibility, interactions, interfaces, ligands,
                            pockets, quality, ramachandran, secondary, shape, surface)

logger = logging.getLogger(__name__)


def _safe(name: str, fn: Callable, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except Exception as exc:                        # one failing module must not stop the others
        logger.warning("%s failed: %s", name, exc)
        return {'error': f'{type(exc).__name__}: {exc}'}


def structure_analyses(loaded, pdb_data: Dict[str, Any], model_index: int = 0, extended: bool = True,
                       flag_low: float = ca_geometry.DEFAULT_LOW, flag_high: float = ca_geometry.DEFAULT_HIGH) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    ss = secondary.assign_secondary_structure(pdb_data)
    out['secondary'] = ss
    ss3 = {(r['chain_id'], r['residue_id']): r['ss3'] for r in ss['residues']}
    out['ca_geometry'] = ca_geometry.annotate(pdb_data, ss3, flag_low, flag_high)
    out['ramachandran'] = ramachandran.ramachandran(pdb_data)
    out['surface'] = _safe('surface', surface.sasa, loaded, model_index)
    out['contacts'] = {
        'map': contacts.contact_map(pdb_data),
        'contact_order': contacts.relative_contact_order(pdb_data),
        'interchain': contacts.interchain_contacts(pdb_data),
    }
    if not extended:
        return out
    out['interactions'] = _safe('interactions', interactions.analyse, pdb_data)
    out['interfaces'] = _safe('interfaces', interfaces.interfaces, loaded, pdb_data, model_index)
    out['quality'] = _safe('quality', quality.per_residue, pdb_data, quality.is_predicted(loaded))
    out['shape'] = _safe('shape', shape.shape, pdb_data)
    out['cbeta'] = _safe('cbeta', cbeta.cbeta_deviations, pdb_data)
    out['ligands'] = _safe('ligands', ligands.environment, loaded, pdb_data, model_index)
    out['pockets'] = _safe('pockets', pockets.find_pockets, pdb_data)
    out['gnm'] = _safe('gnm', flexibility.gnm, pdb_data)
    out['anm'] = _safe('anm', flexibility.anm, pdb_data)
    return out
