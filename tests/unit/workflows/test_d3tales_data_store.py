"""D3TaLES-backed workflow state and data lookups, isolated from live services."""
import os
from pathlib import Path

import pytest
from fireworks import Workflow

from d3tales_api.Workflows import Initialize, utils
from d3tales_api.Workflows.wf_writer import d3tales_wf
from tests.helpers.workflow_helpers import only_task

LOCAL_DB_INFO = Path(__file__).resolve().parents[3] / "db_info.json"
ENV_DB_INFO = os.environ.get("DB_INFO_FILE")
HAS_DB_INFO = bool(ENV_DB_INFO) or LOCAL_DB_INFO.is_file()
pytestmark = [
    pytest.mark.unit,
    pytest.mark.gaussian,
    pytest.mark.skipif(
        not HAS_DB_INFO,
        reason="D3TaLES workflow tests require db_info.json or DB_INFO_FILE",
    ),
]


def test_d3tales_store_is_forwarded_to_all_workflow_tasks(paramset):
    workflow = d3tales_wf(
        paramset,
        identifier="TEST123",
        data_store="d3tales_web",
        wtune=False,
    )
    restored = Workflow.from_dict(workflow.to_dict())

    assert all(only_task(fw)["data_store"] == "d3tales_web" for fw in restored.fws)


def test_initialize_existing_d3tales_molecule_populates_downstream_spec(
    monkeypatch, water_geom
):
    monkeypatch.setattr(
        Initialize,
        "d3t_get_molecule",
        lambda identifier: {
            "_id": identifier,
            "mol_info": {
                "smiles": "O",
                "groundState_charge": 0,
                "groundState_spin": 1,
                "init_structure": {"sites": water_geom},
            },
            "mol_characterization": {"omega": {"value": 0.18}},
        },
    )
    update = Initialize.MoleculeInit(
        identifier="TEST123",
        data_store="d3tales_web",
        mol_opt_geom=water_geom,
    ).run_task({}).update_spec

    assert update == {
        "identifier": "TEST123",
        "smiles": "O",
        "gs_charge": 0,
        "gs_spin": 1,
        "iop_str": "0180000000",
        "data_store": "d3tales_web",
        "mol_opt_geom": water_geom,
        "opt_mol_geom": water_geom,
    }


def test_d3tales_ground_state_uses_remote_value_then_smiles_fallback(monkeypatch):
    calls = []

    def remote_ground_state(identifier, prop):
        calls.append((identifier, prop))
        return -1 if prop == "charge" else None

    monkeypatch.setattr(utils, "d3t_get_ground_state", remote_ground_state)

    assert utils.get_groundState("TEST123", smiles="O", data_store="d3tales_web") == -1
    assert utils.get_groundState(
        "TEST123", smiles="[CH3]", prop="spin", data_store="d3tales_web"
    ) == 2
    assert calls == [("TEST123", "charge"), ("TEST123", "spin")]


def test_d3tales_starting_and_optimized_geometries_use_remote_data(monkeypatch):
    initial = utils.Molecule.from_str("1\nH\nH 0 0 0", "xyz")
    optimized_sites = [
        {
            "name": "H",
            "species": [{"element": "H", "occu": 1}],
            "xyz": [0.0, 0.0, 0.0],
            "properties": {},
        }
    ]
    calls = []
    monkeypatch.setattr(
        utils,
        "d3t_get_init_structure",
        lambda identifier: calls.append(("initial", identifier)) or initial,
    )
    monkeypatch.setattr(
        utils,
        "d3t_get_raw_computation",
        lambda geometry_hash, fields: calls.append((geometry_hash, fields))
        or {"geometry": optimized_sites},
    )

    assert utils.start_from_smiles("TEST123", None, data_store="d3tales_web") is initial
    optimized = utils.get_db_geom("HASH123", data_store="d3tales_web")
    assert len(optimized) == 1
    assert optimized[0].specie.symbol == "H"
    assert calls == [
        ("initial", "TEST123"),
        ("HASH123", "data.geometry"),
    ]


def test_initialize_rejects_unknown_d3tales_identifier_without_smiles(monkeypatch):
    monkeypatch.setattr(Initialize, "d3t_get_molecule", lambda identifier: None)
    monkeypatch.setattr(Initialize, "d3t_get_smiles", lambda identifier: "")
    with pytest.raises(ValueError, match="SMILES"):
        Initialize.MoleculeInit(
            identifier="MISSING",
            data_store="d3tales_web",
        ).run_task({})


def test_web_store_requires_pre_registered_molecule(monkeypatch):
    monkeypatch.setattr(Initialize, "d3t_get_molecule", lambda identifier: None)
    monkeypatch.setattr(Initialize, "d3t_get_smiles", lambda identifier: "")
    with pytest.raises(ValueError, match="Pre-register"):
        Initialize.MoleculeInit(
            smiles="O",
            data_store="d3tales_web",
        ).run_task({})
