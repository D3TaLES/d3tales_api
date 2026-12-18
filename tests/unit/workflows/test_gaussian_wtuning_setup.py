import os

import pytest

from d3tales_api.Workflows.Gaussian import GaussianBase, RunWtuning
from d3tales_api.Workflows.ParamSet import GaussianParameters
from d3tales_api.Workflows.utils import WTUNING_KEY, local_record, read_local_result, save_local_result
from d3tales_api.Workflows.wtuning import WtuningJob


def _task(tmp_path, **kwargs):
    params = GaussianParameters(
        functional="LC-wHPBE", basis_set="def2-SVP", charge=0, multiplicity=1,
        route_parameters={"scf": "xqc"}, input_parameters={"custom": "value"},
        link0_parameters={"%mem": "12GB"},
    )
    return RunWtuning(
        name="wtuning", paramset=params, path=str(tmp_path), geometry="opt_mol",
        data_store="local", **kwargs,
    )


def _spec(water_geom):
    return {
        "identifier": "M1", "smiles": "O", "gs_charge": 0, "gs_spin": 1,
        "opt_mol_geom": water_geom,
    }


def test_cached_tuning_uses_base_setup_and_forwards_inputs(tmp_path, monkeypatch, water_geom):
    monkeypatch.chdir(tmp_path)
    results = tmp_path / "M1" / "gaussian" / "results"
    save_local_result(str(results), local_record(WTUNING_KEY, "M1", "wtuning", {"omega": 0.2}))
    task = _task(tmp_path, check_if_already_run=True, memory="8GB")

    action = task.run_task(_spec(water_geom))

    assert isinstance(task, GaussianBase)
    assert action.update_spec["iop_str"] == "0200000000"
    assert action.update_spec["opt_mol_geom"] == water_geom
    assert action.update_spec["smiles"] == "O"
    assert os.path.normpath(task.working_dir) == str(tmp_path / "M1" / "gaussian" / "wtuning")
    assert task.paramset.link0_parameters["%mem"] == "8GB"
    assert "iop(3/107=" not in (tmp_path / "M1" / "gaussian" / "wtuning" / "wtuning.com").read_text()


def test_tuning_calculations_use_base_resources_and_input_parameters(tmp_path, monkeypatch, water_geom):
    monkeypatch.chdir(tmp_path)
    inputs = []

    def fake_gaussian(filename, command):
        assert command == "g16"
        with open(filename) as stream:
            inputs.append(stream.read())
        return filename + ".log"

    def single_evaluation(func, lower, upper, **kwargs):
        return 0.2, func(0.2), 0, 1

    monkeypatch.setattr(WtuningJob, "gauss_run", staticmethod(fake_gaussian))
    monkeypatch.setattr(WtuningJob, "omega_extract", staticmethod(lambda filename: [-10.0, -5.0, 1.0]))
    monkeypatch.setattr("d3tales_api.Workflows.wtuning.optimize.fminbound", single_evaluation)
    monkeypatch.setattr("d3tales_api.Workflows.Gaussian.get_hash_id", lambda *args, **kwargs: "hash")
    archives = []
    monkeypatch.setattr(
        "d3tales_api.Workflows.Gaussian.archive_and_cleanup",
        lambda *args, **kwargs: archives.append(kwargs),
    )
    task = _task(
        tmp_path, check_if_already_run=False, restricted=False, g16_cmd="g16",
        memory="8GB", cpu_list="0-3", gpu_cpu="0=0", rclone_output_dir="remote:results",
    )

    with pytest.warns(UserWarning, match="max cycles"):
        action = task.run_task({**_spec(water_geom), "iop_str": "0300000000"})

    assert len(inputs) == 2
    for text in inputs:
        assert "%mem=8GB" in text
        assert "%CPU=0-3" in text
        assert "%GPUCPU=0=0" in text
        assert "8GBGB" not in text
        assert "ULC-wHPBE" in text
        assert "0200000000" in text
        assert "0300000000" not in text
        assert "custom=value" in text
    assert action.update_spec["iop_str"] == "0200000000"
    assert archives == [{"rclone_output_dir": "remote:results", "molecule_id": "M1", "software": "Gaussian"}]
    assert action.update_spec["opt_mol_geom"] == water_geom
    record = read_local_result(str(tmp_path / "M1" / "gaussian" / "results"), WTUNING_KEY)
    assert record["omega"] == pytest.approx(0.2)
    assert record["conditions"]["functional"] == "LC-wHPBE"
    assert task["paramset"].link0_parameters == {"%mem": "12GB"}
    assert os.path.isfile(task.file_com)


def test_tuning_requires_gaussian_executable_when_not_cached(tmp_path, monkeypatch, water_geom):
    monkeypatch.chdir(tmp_path)
    task = _task(tmp_path, check_if_already_run=False)
    with pytest.raises(KeyError, match="g16_cmd"):
        task.run_task(_spec(water_geom))


def test_tuning_uses_base_smiles_geometry_fallback(tmp_path, monkeypatch, water_geom):
    from pymatgen.core import Molecule, Site

    monkeypatch.chdir(tmp_path)
    molecule = Molecule.from_sites([Site.from_dict(site) for site in water_geom])
    monkeypatch.setattr("d3tales_api.Workflows.Gaussian.get_db_geom", lambda *args, **kwargs: None)
    monkeypatch.setattr("d3tales_api.Workflows.Gaussian.start_from_smiles", lambda *args, **kwargs: molecule)
    results = tmp_path / "M1" / "gaussian" / "results"
    save_local_result(str(results), local_record(WTUNING_KEY, "M1", "wtuning", {"omega": 0.2}))
    task = _task(tmp_path, check_if_already_run=True)
    spec = _spec(water_geom)
    del spec["opt_mol_geom"]
    spec["geom_from_smiles"] = True

    action = task.run_task(spec)

    assert task.mol == molecule
    assert action.update_spec["iop_str"] == "0200000000"


def test_tuning_propagates_base_atom_limit_action(tmp_path, monkeypatch, water_geom):
    monkeypatch.chdir(tmp_path)
    task = _task(tmp_path, check_if_already_run=False)
    spec = _spec(water_geom)
    spec["opt_mol_geom"] = [water_geom[0]] * 201

    action = task.run_task(spec)

    assert action.defuse_children
    assert "201 atoms" in action.update_spec["defuser_reason"]
