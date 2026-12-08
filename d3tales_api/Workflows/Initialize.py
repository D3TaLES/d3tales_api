import os
import math
from rdkit.Chem import MolFromSmiles, MolToSmiles
from pymatgen.core.structure import Molecule
from fireworks import FiretaskBase, explicit_serialize, FWAction
from d3tales_api.Workflows.utils import (get_data_store, get_groundState, local_identifier, get_store_dir,
                                         get_local_output_dir, write_json, omega_to_iop)
from d3tales_api.D3database.workflow_adapter import (
    d3t_get_molecule,
    d3t_get_smiles,
    d3t_direct_get_molecule,
    d3t_direct_get_smiles,
    d3t_direct_register_molecule,
)

INIT_GEOMETRY = "opt_mol"


def _geom_spec(mol_opt_geom):
    spec = {"mol_opt_geom": mol_opt_geom}
    if mol_opt_geom:
        spec["{}_geom".format(INIT_GEOMETRY)] = mol_opt_geom
    return spec


def _structure_to_sites(structure):
    if structure is None:
        return None
    if isinstance(structure, list):
        return structure
    if isinstance(structure, dict):
        return structure.get("sites", structure)
    if isinstance(structure, str):
        try:
            return Molecule.from_str(structure, "xyz").as_dict().get("sites")
        except Exception:
            return None
    if hasattr(structure, "as_dict"):
        return structure.as_dict().get("sites")
    return None


def _iop_from_omega(omega_value):
    try:
        tuned_w = float(omega_value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(tuned_w):
        return None
    return omega_to_iop(tuned_w)


@explicit_serialize
class MoleculeInit(FiretaskBase):
    def run_task(self, fw_spec):
        data_store = get_data_store(self, fw_spec)
        identifier = self.get('identifier', )
        smiles = self.get('smiles', )
        name = self.get('mol_name', )
        mol_opt_geom = self.get('mol_opt_geom', None)
        name_list = [name] if name else []

        if data_store == "local":
            if not smiles:
                if identifier:
                    return FWAction(update_spec={"identifier": identifier, "data_store": data_store,
                                                 **_geom_spec(mol_opt_geom)})
                raise ValueError("MoleculeInit requires a SMILES (or an identifier) when data_store='local'.")
            clean_smiles = MolToSmiles(MolFromSmiles(smiles))
            identifier = identifier or local_identifier(clean_smiles)
            gs_charge = get_groundState(identifier, clean_smiles, prop='charge', data_store=data_store)
            gs_spin = get_groundState(identifier, clean_smiles, prop='spin', data_store=data_store)

            # Molecule-level record (local stand-in for the frontend mol_info entry)
            local_output_dir = get_local_output_dir(self, fw_spec)
            if local_output_dir:
                write_json(os.path.join(get_store_dir(identifier, local_output_dir), "mol_info.json"),
                           {"_id": identifier, "mol_info": {"smiles": clean_smiles, "names": name_list,
                                                            "groundState_charge": gs_charge,
                                                            "groundState_spin": gs_spin}})
            return FWAction(update_spec={"identifier": identifier, "smiles": clean_smiles, "gs_charge": gs_charge,
                                         "gs_spin": gs_spin, "data_store": data_store,
                                         **_geom_spec(mol_opt_geom)})

            # Database-backed D3TaLES modes.
        if identifier:
            document = {}
            if data_store == "d3tales_web":
                document = d3t_get_molecule(identifier) or {}
            elif data_store == "d3tales_direct":
                document = d3t_direct_get_molecule(identifier) or {}

            mol_info = document.get("mol_info", {})
            stored_smiles = mol_info.get("smiles")
            if stored_smiles is None:
                get_smiles = d3t_get_smiles if data_store == "d3tales_web" else d3t_direct_get_smiles
                stored_smiles = get_smiles(identifier)
            if stored_smiles:
                gs_charge = mol_info.get("groundState_charge")
                gs_spin = mol_info.get("groundState_spin")
                gs_charge = int(gs_charge) if gs_charge is not None else get_groundState(
                    identifier, stored_smiles, prop="charge", data_store=data_store
                )
                gs_spin = int(gs_spin) if gs_spin is not None else get_groundState(
                    identifier, stored_smiles, prop="spin", data_store=data_store
                )
                omega_value = document.get("mol_characterization", {}).get("omega", {}).get("value")
                iop_str = _iop_from_omega(omega_value)
                cached_geom = mol_opt_geom or _structure_to_sites(mol_info.get("init_structure"))
                update_spec = {
                    "identifier": identifier,
                    "smiles": stored_smiles,
                    "gs_charge": gs_charge,
                    "gs_spin": gs_spin,
                    "data_store": data_store,
                    **_geom_spec(cached_geom),
                }
                if iop_str:
                    update_spec["iop_str"] = iop_str
                return FWAction(update_spec={
                    **update_spec,
                })
        if not smiles:
            raise ValueError(
                "MoleculeInit requires a SMILES when the identifier is not found in D3TaLES."
            )
        molecule = MolFromSmiles(smiles)
        if molecule is None:
            raise ValueError("MoleculeInit received an invalid SMILES string: {!r}".format(smiles))

        group = self.get('origin_group', 'Risko')
        public = self.get('public', False)
        clean_smiles = MolToSmiles(molecule)
        if data_store == "d3tales_web":
            raise ValueError(
                "d3tales_web cannot register new molecules through the website API. "
                "Pre-register the molecule and pass identifier, or use d3tales_direct."
            )
        new_id, gs_charge, gs_spin = d3t_direct_register_molecule(
            clean_smiles, names=name_list, origin_group=group, public=public
        )
        return FWAction(update_spec={"identifier": new_id, "smiles": clean_smiles, "gs_charge": gs_charge,
                                     "gs_spin": gs_spin, "data_store": data_store,
                                     **_geom_spec(mol_opt_geom)})
