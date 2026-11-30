import argparse
import json
from pathlib import Path

from fireworks import LaunchPad
from d3tales_api.Workflows.ParamSet import GausParamSet
from d3tales_api.Workflows.wf_writer import d3tales_wf


BASE_DIR = Path(__file__).resolve().parent


def _read_ids(filename):
    """Read IDs from a JSON list/object or a comma/newline-delimited text file."""
    path = Path(filename)
    if not path.is_file():
        raise FileNotFoundError("Identifier file not found: {}".format(path))

    text = path.read_text(encoding="utf-8").strip()
    if not text:
        return []

    try:
        data = json.loads(text)
    except json.JSONDecodeError:
        return [value.strip() for value in text.replace(",", "\n").splitlines() if value.strip()]

    if isinstance(data, list):
        ids = data
    elif isinstance(data, dict):
        ids = data.get("ids")
        if ids is None:
            ids = [value for key, value in data.items() if key != "origin"]
    else:
        raise ValueError("Identifier file must contain a JSON list/object or plain text IDs.")

    if not isinstance(ids, list) or not all(isinstance(value, str) and value for value in ids):
        raise ValueError("Identifier file must contain a list of non-empty string IDs.")
    return ids


def _read_smiles_file(filename, default_origin):
    """Read a JSON object mapping molecule names to SMILES strings."""
    path = Path(filename)
    if not path.is_file():
        raise FileNotFoundError("Molecule file not found: {}".format(path))

    with path.open(encoding="utf-8") as handle:
        data = json.load(handle)

    if not isinstance(data, dict):
        raise ValueError("SMILES input file must contain a JSON object mapping names to SMILES.")

    origin = data.pop("origin", None) or default_origin
    molecules = []
    for name, smiles in data.items():
        if not isinstance(smiles, str) or not smiles.strip():
            raise ValueError("Expected a non-empty SMILES string for {!r}.".format(name))
        molecules.append((smiles, name))
    return molecules, origin


def populate_d3_lpad(
    filename=None,
    file_of_ids=False,
    ids_list=None,
    smiles_list=None,
    required_name_string="",
    priority=4,
    public=True,
    default_origin="Risko",
    check_if_already_run=False,
    solvent="acetonitrile",
    param_tag="gaus_",
    hf_mol_opt=False,
    restricted=True,
    wtune=True,
    run_nto=False,
    wf_tag="",
    data_store="d3tales_direct",
    software="gaussian",
):
    """Build and submit d3tales_wf workflows for molecule IDs or SMILES strings."""
    if ids_list is not None and (smiles_list is not None or file_of_ids):
        raise ValueError("Choose only one of ids_list, smiles_list, or file_of_ids.")
    if smiles_list is not None and file_of_ids:
        raise ValueError("Choose only one of smiles_list or file_of_ids.")

    origin = default_origin
    if ids_list is not None:
        molecules = [(identifier, None) for identifier in ids_list]
        use_identifiers = True
    elif smiles_list is not None:
        molecules = [(smiles, None) for smiles in smiles_list]
        use_identifiers = False
    elif file_of_ids:
        if filename is None:
            raise ValueError("filename is required when file_of_ids=True.")
        molecules = [(identifier, None) for identifier in _read_ids(filename)]
        use_identifiers = True
    else:
        if filename is None:
            raise ValueError("Provide a molecule filename, ids_list, or smiles_list.")
        molecules, origin = _read_smiles_file(filename, default_origin)
        use_identifiers = False

    param_file = BASE_DIR / "parameters" / (param_tag + "parameter_file.json")
    launchpad_file = BASE_DIR.parent / "config" / "my_launchpad.yaml"
    if not param_file.is_file():
        raise FileNotFoundError("Parameter file not found: {}".format(param_file))
    if not launchpad_file.is_file():
        raise FileNotFoundError("LaunchPad configuration not found: {}".format(launchpad_file))

    paramset = GausParamSet.from_json(str(param_file))
    launchpad = LaunchPad.from_file(str(launchpad_file))

    if not restricted:
        gaussian_file_name = "gaussian_ur"
    elif hf_mol_opt:
        gaussian_file_name = "gaussian_hf"
    else:
        gaussian_file_name = "gaussian"

    common_kwargs = {
        "paramset": paramset,
        "public": public,
        "data_store": data_store,
        "software": software,
        "check_if_already_run": check_if_already_run,
        "priority": priority,
        "gaussian_file_name": gaussian_file_name,
        "restricted": restricted,
        "wtune": wtune,
        "run_nto": run_nto,
        "origin_group": origin,
        "wf_tag": wf_tag,
        "solvent": solvent,
        "hf_mol_opt": hf_mol_opt,
    }

    root_fw_ids = []
    for molecule, name in molecules:
        if use_identifiers:
            molecule_kwargs = {"identifier": molecule}
        else:
            if required_name_string and (
                not name or required_name_string not in name
            ):
                continue
            molecule_kwargs = {"smiles": molecule}
            if name:
                molecule_kwargs["mol_name"] = name

        workflow = d3tales_wf(**{**common_kwargs, **molecule_kwargs})
        added_fw_ids = launchpad.add_wf(workflow)
        if not added_fw_ids:
            raise RuntimeError("FireWorks did not return IDs for the submitted workflow.")
        root_fw_ids.append(next(iter(added_fw_ids.values())))

    print("Added {} workflows to the launchpad".format(len(root_fw_ids)))
    print("FW ID List:", root_fw_ids)
    return root_fw_ids


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Launch D3TaLES FireWorks workflows.")
    parser.add_argument("filename", type=str, help="SMILES JSON file or identifier file")
    parser.add_argument("-p", "--priority", type=int, default=2, help="FireWorks priority")

    input_kind = parser.add_mutually_exclusive_group()
    input_kind.add_argument(
        "-i",
        "--id-list",
        action="store_true",
        help="filename is a comma-separated list of molecule IDs",
    )
    input_kind.add_argument(
        "-i_f",
        "--id-list-file",
        action="store_true",
        help="filename contains molecule IDs",
    )

    args = parser.parse_args()
    cli_options = {
        "default_origin": "Risko",
        "data_store": "d3tales_direct",
        "check_if_already_run": False,
        "solvent": "acetonitrile",
        "param_tag": "gaus_",
        "hf_mol_opt": False,
        "restricted": True,
        "wtune": True,
        "run_nto": False,
        "wf_tag": "",
        "software": "gaussian",
    }

    if args.id_list:
        populate_d3_lpad(
            ids_list=[value.strip() for value in args.filename.split(",") if value.strip()],
            priority=args.priority,
            **cli_options,
        )
    elif args.id_list_file:
        populate_d3_lpad(
            filename=args.filename,
            file_of_ids=True,
            priority=args.priority,
            **cli_options,
        )
    else:
        populate_d3_lpad(filename=args.filename, priority=args.priority, **cli_options)
