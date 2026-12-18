import os
import re
import json
import hashlib
import glob
import zipfile
import shutil
import subprocess
import warnings
from monty.json import MontyEncoder

from pymatgen.core.sites import Site
from pymatgen.core.structure import Molecule
from pymatgen.io.gaussian import GaussianInput, GaussianOutput

from rdkit.Chem import MolFromSmiles, AllChem, MolToInchiKey
from rdkit.Chem.rdmolops import GetFormalCharge, AddHs
from rdkit.Chem.Descriptors import NumRadicalElectrons
from d3tales_api.D3database.workflow_adapter import (
    d3t_get_smiles,
    d3t_get_init_structure,
    d3t_get_ground_state,
    d3t_get_omega,
    d3t_get_raw_computation,
    d3t_direct_get_smiles,
    d3t_direct_get_init_structure,
    d3t_direct_get_ground_state,
    d3t_direct_get_omega,
    d3t_direct_get_raw_computation,
)
from d3tales_api.Workflows.runtime import (
    AFLOW,
    DATA_STORES,
    DB_FILE,
    DEFAULT_DATA_STORE,
    G16_CMD,
    GAMMA_VASP_CMD,
    GAUSSIAN_CPU_LIST,
    GAUSSIAN_GPU_CPU,
    GAUSSIAN_MEMORY,
    GAUSSIAN_NPROCSHARED,
    LOCAL_OUTPUT_DIR,
    LOCAL_RESULTS_DIR,
    MA_DEF2,
    ORCA_CMD,
    PATH,
    PROC_VM_KEY,
    RUNFILE_LOG,
    VASP_CMD,
    WTUNING_KEY,
    ZINDOBIN,
    ZINDOCTBIN,
    ZINDOLIB,
    resolve_data_store,
    resolve_runtime_field,
    spec_or_task,
)
file_path = os.path.dirname(os.path.realpath(__file__))

# Copyright 2021, University of Kentucky

# DATA STORE FUNCTIONS
def get_data_store(task=None, fw_spec=None):
    """
    Get the data store for a FireTask. Precedence: fw_spec, then task parameter, then DEFAULT_DATA_STORE.
    """
    return resolve_data_store(task, fw_spec)


def _validate_data_store(data_store):
    return resolve_data_store({"data_store": data_store})


def get_local_output_dir(task=None, fw_spec=None):
    """
    Folder for local JSON records. Precedence:

    * ``local_output_dir`` in ``fw_spec`` or task kwargs (a path or environment
      placeholder such as ``>>local_output_dir<<``).
    * ``local_output_dir`` in the FireWorker environment (``my_fworker.yaml``).
    * If unset, records go to ``<calc_dir>/results``.

    Unlike env_chk(strict=True), a missing FireWorker key returns None instead of raising.
    """
    return resolve_runtime_field(task, fw_spec, "local_output_dir", LOCAL_OUTPUT_DIR)


def get_store_dir(identifier, local_output_dir=None, calc_dir=None):
    """
    Directory holding the local JSON records for one molecule.

    If ``local_output_dir`` is set, records are stored in
    ``<local_output_dir>/<identifier>``. Otherwise, they are stored in
    ``<calc_dir>/results``.

    Always absolute, because tasks chdir into their working directories.
    """
    if local_output_dir:
        return os.path.join(os.path.abspath(os.path.expandvars(os.path.expanduser(str(local_output_dir)))),
                            str(identifier))
    if calc_dir:
        return os.path.join(os.path.abspath(calc_dir), LOCAL_RESULTS_DIR)
    return None


def local_identifier(smiles):
    """Database-free molecule identifier (InChIKey; filesystem safe)."""
    if not smiles:
        raise ValueError("A SMILES string is required to create a local identifier.")
    mol = MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES string: {!r}".format(smiles))
    return MolToInchiKey(mol)


def omega_to_iop(tuned_w):
    return str(int(tuned_w * 1e4)).zfill(5) + "00000"


def local_record(_hash, identifier, calc_type, data):
    """Envelope that mirrors a D3TaLES backend computation document."""
    return {"_id": _hash, "mol_id": identifier, "calculation_type": calc_type, "data": data}


def write_json(filename, data):
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    tmp_filename = filename + ".tmp"
    with open(tmp_filename, 'w') as fn:
        json.dump(data, fn, cls=MontyEncoder, indent=2)
    os.replace(tmp_filename, filename)  # atomic: safe when several Fireworks write to the same folder


def save_local_result(store_dir, record, key=None):
    """Write a record to <store_dir>/<calculation_type>_<key or _id>.json (one file per calculation)."""
    filename = os.path.join(store_dir, "{}_{}.json".format(record["calculation_type"], key or record["_id"]))
    write_json(filename, record)
    return filename


def read_local_result(store_dir, key):
    """Return the `data` dict of the record whose _id is `key` (newest if several); {} if none."""
    if not store_dir or not key:
        return {}
    matches = sorted(glob.glob(os.path.join(store_dir, "*_{}.json".format(key))), key=os.path.getmtime)
    if not matches:
        return {}
    with open(matches[-1], 'r') as fn:
        return json.load(fn).get("data", {})


def get_omega(identifier, data_store=DEFAULT_DATA_STORE, store_dir=None, engine=None):
    """Return a previously tuned omega value (float) or None."""
    data_store = _validate_data_store(data_store)
    if data_store == "d3tales_web":
        return d3t_get_omega(identifier)
    if data_store == "d3tales_direct":
        return d3t_direct_get_omega(identifier, engine=engine)
    return read_local_result(store_dir, WTUNING_KEY).get("omega")


def get_existing_data(_hash, data_store=DEFAULT_DATA_STORE, store_dir=None):
    """Return the stored data dict for a calculation, or {} if it has not been run."""
    data_store = _validate_data_store(data_store)
    if data_store == "d3tales_web":
        return d3t_get_raw_computation(_hash) or {}
    if data_store == "d3tales_direct":
        return d3t_direct_get_raw_computation(_hash) or {}
    return read_local_result(store_dir, _hash)


# FUNCTIONS

def runtime_from_log(logfile):
    import re

    time_patt = re.compile(r"\d+(?:\.\d+)?")
    time_data = []

    with open(logfile, "r") as f:
        line = f.readline()

        while line != "":
            if re.match("Job cpu time", line.strip()):
                time_data.extend(time_patt.findall(line))
            line = f.readline()

    if time_data:
        time_data = [float(time) for time in time_data]
        runtime = (time_data[0] * 86400 + time_data[1] * 3600 + time_data[2] * 60 + time_data[3]) / 3600
    else:
        runtime = 0

    return round(runtime, 3)


def generate_gaussian_input(paramset=None, mol=None, dieze_tag="#P"):
    route_parameters = paramset.route_parameters
    input_parameters = paramset.input_parameters
    link0_parameters = paramset.link0_parameters
    charge = paramset.charge
    multiplicity = paramset.multiplicity
    functional = paramset.functional
    basis_set = paramset.basis_set

    ginput = GaussianInput(mol=mol, charge=charge, spin_multiplicity=multiplicity,
                           title=None, functional=functional, basis_set=basis_set, link0_parameters=link0_parameters,
                           route_parameters=route_parameters, input_parameters=input_parameters, dieze_tag=dieze_tag)
    return ginput


def get_central_dihed(rdk_mol):
    """
    function for recording central dihedral atom numbers
    """
    # find all potential center bonds (single bonds between carbons)
    potential_cntbond = []
    for bond in rdk_mol.GetBonds():
        if str(bond.GetBondType()) == 'SINGLE':
            atom_a = bond.GetBeginAtom()
            atom_b = bond.GetEndAtom()
            bond_atoms = [atom_a, atom_b]
            if atom_a.GetAtomicNum() == 6 and atom_b.GetAtomicNum() == 6:
                potential_cntbond.append(bond_atoms)

    # find central bond
    num_cnt_bond = int((len(potential_cntbond) - 1) / 2)
    cnt_bond = potential_cntbond[num_cnt_bond]

    cntatom_a = cnt_bond[0]
    cntatom_b = cnt_bond[1]
    dihed1 = []
    dihed2 = []

    # assemble list of atoms in first dihedral angle
    for n in cntatom_a.GetNeighbors():
        if n.GetIdx() != cntatom_b.GetIdx():
            dihed1.append(n.GetIdx())
            dihed1.extend((cntatom_a.GetIdx(), cntatom_b.GetIdx()))
            break
    for n in cntatom_b.GetNeighbors():
        if n.GetIdx() != cntatom_a.GetIdx():
            dihed1.append(n.GetIdx())
            break
    # assemble list of atoms in second dihedral angle
    for n in cntatom_a.GetNeighbors():
        dihed2.append(n.GetIdx()) if n.GetIdx() not in dihed1 else dihed1
    dihed2.extend((cntatom_a.GetIdx(), cntatom_b.GetIdx()))
    for n in cntatom_b.GetNeighbors():
        dihed2.append(n.GetIdx()) if n.GetIdx() not in dihed1 else dihed1

    return [dihed1, dihed2]


def get_scfs(logfile):
    energies = []
    with open(logfile, "r") as f:
        line = f.readline()
        while line != "":
            if re.search(r"^\sSCF Done:", line):
                energies.append(line.split(" ")[4])
    return energies


def parse_tddft(tddft_logfile):
    # read the log files
    excitations = get_tddft_excitations(tddft_logfile)

    # get descriptors
    singlet_excitation_energy = excitations["Singlet"]
    triplet_excitation_energy = excitations["Triplet"]

    # get absorption spectrum (pymatgen.io.gaussian Gaussian.get_spectre_plot truncated)
    import scipy.constants as cst
    import numpy as np
    from scipy.stats import norm

    transitions = singlet_excitation_energy
    sigma = 0.50
    step = 0.01

    minval = min([val[0] for val in transitions]) - 5.0 * sigma
    maxval = max([val[0] for val in transitions]) + 5.0 * sigma
    npts = int((maxval - minval) / step) + 1

    eneval = np.linspace(minval, maxval, npts)  # in eV
    lambdaval = [cst.h * cst.c / (val * cst.e) * 1.e9
                 for val in eneval]  # in nm

    # sum of gaussian functions
    spectre = np.zeros(npts)
    for trans in transitions:
        spectre += trans[2] * norm.pdf(eneval, trans[0], sigma)
    spectre /= spectre.max()
    singlet_spectra_data = {"energies": eneval, "lambda": lambdaval, "xas": spectre}

    # for plotting in frontend
    abs_plot = [{"x": [round(x, 0) for x in singlet_spectra_data["lambda"]],
                 "y": singlet_spectra_data["xas"], "mode": 'lines',
                 "name": "absorption",
                 "line": {
                     "color": "#003396",
                     "width": 3
                 }}]
    singlet_spectra_data.update({"abs_plot": abs_plot})

    # add results to DB
    descriptors = {
        "vs0s1": singlet_excitation_energy[0][0],
        "vs0t1": triplet_excitation_energy[0][0],
    }

    visuals = {"exec_singlet": singlet_spectra_data}

    timings = {"tddft": runtime_from_log(tddft_logfile)}

    d_results = {"descriptors": descriptors,
                 "visuals": visuals,
                 "timings": timings,
                 }

    return d_results


def get_hash_id(identifier, filepath, calc_type, output_file=None, **kwargs):
    from d3tales_api.Processors.parser_dft import ProcessGausLog  # lazy: Processors is the next module to decouple
    metadata = {"calculation_type": calc_type, "mol_file": filepath, "wtuning_output": output_file, **kwargs}
    process_data = ProcessGausLog(_id=identifier, metadata=metadata)
    return process_data.hash_id


def orig_hash_id(_id, calculation_type, functional, basis_set, tuning_parameter=None, solvent=None):
    """
    Hash ID
    """
    conditions = orig_conditions(functional=functional, basis_set=basis_set, tuning_parameter=tuning_parameter, solvent=solvent)
    hash_dict = {
        "_id": _id,
        "calculation_type": calculation_type,
        "conditions": conditions,
    }
    dhash = hashlib.md5()
    encoded = json.dumps(hash_dict, sort_keys=True).encode()
    dhash.update(encoded)
    return dhash.hexdigest()


def orig_conditions(functional, basis_set, tuning_parameter=None, solvent=None, ):
    """
    Dictionary of conditions (in accordance with D3TaLES backend schema)
    """
    data_dict = {
        "data_source": 'dft',
        "code_name": 'Gaussian',
        "code_version": '16',
        "functional": functional,
        "basis_set": basis_set,
    }
    if tuning_parameter:
        if "." not in str(tuning_parameter):
            tuning_parameter = float('0.{}'.format(tuning_parameter[1:5]))
        data_dict['tuning_parameter'] = tuning_parameter
    if solvent:
        dielectric_constant = {"acetonitrile": 35.688}
        data_dict['solvent'] = {
            'name': solvent.capitalize(),
            'model': 'implicit_solvent',
            'dielectric_constant': dielectric_constant.get(solvent.lower())
        }
    return data_dict


def start_from_smiles(identifier, smiles, data_store=DEFAULT_DATA_STORE):
    """
    Get input geometry from the selected D3TaLES store or generate it from SMILES.
    :return: pymatgen mol object
    """
    data_store = _validate_data_store(data_store)
    if data_store == "d3tales_web":
        try:
            return d3t_get_init_structure(identifier)
        except LookupError:
            smiles = smiles or d3t_get_smiles(identifier)
    elif data_store == "d3tales_direct":
        try:
            return d3t_direct_get_init_structure(identifier)
        except LookupError:
            smiles = smiles or d3t_direct_get_smiles(identifier)
    if not smiles:
        raise ValueError("Cannot generate a starting geometry for {}: no SMILES provided.".format(identifier))
    return generate_forcefield_conformer(smiles)


def generate_forcefield_conformer(smiles):
    """Generate a 3D starting geometry from SMILES using RDKit force fields."""
    if not smiles:
        raise ValueError("A SMILES string is required to generate a force-field conformer.")
    from d3tales_api.Processors.info_from_smiles import find_lowest_e_conf

    return Molecule.from_str(find_lowest_e_conf(smiles), "xyz")


def forcefield_conformer_for_task(task, fw_spec):
    """Always generate an RDKit conformer for the initial molecular optimization."""
    if not task.get("forcefield_conformer", False) and task.get("name") != "opt_mol":
        return None
    smiles = spec_or_task(task, fw_spec, "smiles")
    if not smiles:
        raise ValueError("A SMILES string is required for the molecular force-field optimization.")
    return generate_forcefield_conformer(smiles)


def get_groundState(identifier, smiles=None, prop='charge', data_store=DEFAULT_DATA_STORE):
    """
    Get ground-state charge or spin from the selected D3TaLES store or infer it from SMILES.
    :return: int
    """
    data_store = _validate_data_store(data_store)
    if data_store == "d3tales_web":
        value = d3t_get_ground_state(identifier, prop)
        if value is not None:
            return value
    elif data_store == "d3tales_direct":
        value = d3t_direct_get_ground_state(identifier, prop)
        if value is not None:
            return value
    if smiles:
        rdkmol = MolFromSmiles(smiles)
        if rdkmol is None:
            raise ValueError("Invalid SMILES string for {}: {!r}".format(identifier, smiles))
        if prop == 'charge':
            return GetFormalCharge(rdkmol)
        if prop == 'spin':
            return NumRadicalElectrons(rdkmol) + 1
        raise ValueError("prop must be 'charge' or 'spin', not {!r}".format(prop))
    raise ValueError(f"No ground state found for {identifier} (data_store={data_store}). A SMILES must be specified")


def get_db_geom(input_geometry_hash, error_raise=False, data_store=DEFAULT_DATA_STORE, store_dir=None):
    """
    get input geometry from the data store
    :param store_dir: str, folder holding local JSON records (local data store only)
    :return: pymatgen mol object
    """
    data_store = _validate_data_store(data_store)
    if data_store == "d3tales_web":
        record = d3t_get_raw_computation(input_geometry_hash, fields="data.geometry")
    elif data_store == "d3tales_direct":
        record = d3t_direct_get_raw_computation(input_geometry_hash, fields="data.geometry")
    else:
        record = read_local_result(store_dir, input_geometry_hash) or None
    if record is None:
        if error_raise:
            raise LookupError("Starting geometry with hash {} not found.".format(input_geometry_hash))
        return None
    dict_sites = record.get('geometry')
    if not dict_sites:
        if error_raise:
            raise LookupError("There is not starting gemetry for computation item {}".format(input_geometry_hash))
        return None
    return Molecule.from_sites([Site.from_dict(sd) for sd in dict_sites])


def zip_files(file_list, zip_name='upload_zip.zip'):
    zip_path = os.path.abspath(os.path.expandvars(os.path.expanduser(str(zip_name))))
    os.makedirs(os.path.dirname(zip_path) or os.getcwd(), exist_ok=True)
    existing = [os.path.abspath(path) for path in file_list if path and os.path.isfile(path)]
    with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as zipF:
        for file in existing:
            if os.path.abspath(file) != zip_path:
                zipF.write(file, arcname=os.path.basename(file))
    return zip_path


def push_archive_with_rclone(archive_path, rclone_output_dir, molecule_id=None, software=None):
    """Copy an archive to an rclone destination configured on a FireWorker."""
    if not rclone_output_dir:
        return None
    for name, value in (("molecule_id", molecule_id), ("software", software)):
        if not isinstance(value, str) or not value or value in (".", "..") or "/" in value or "\\" in value:
            raise ValueError("{} must be a non-empty path component".format(name))
    rclone = shutil.which("rclone")
    if not rclone:
        raise RuntimeError(
            "rclone_output_dir is configured but rclone is not available on this FireWorker."
        )
    destination = os.path.expandvars(os.path.expanduser(str(rclone_output_dir)))
    separator = "" if destination.endswith(("/", ":")) else "/"
    destination = "{}{}{}/computation/{}".format(destination, separator, molecule_id, software.lower())
    command = [rclone, "copy", os.path.abspath(archive_path), destination, "--transfers", "4"]
    result = subprocess.run(command, check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            "rclone archive transfer failed (exit {}): {}".format(
                result.returncode, result.stderr.strip() or result.stdout.strip()
            )
        )
    return destination


def archive_and_cleanup(directory, save_files, zip_path, rclone_output_dir=None, molecule_id=None, software=None):
    """Zip saved output, push it if configured, and remove every other entry in the directory."""
    archive = zip_files(save_files, zip_name=zip_path)
    push_archive_with_rclone(archive, rclone_output_dir, molecule_id=molecule_id, software=software)
    archive_abs = os.path.abspath(archive)
    for name in os.listdir(directory):
        path = os.path.join(directory, name)
        if os.path.abspath(path) == archive_abs:
            continue
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path)
        else:
            os.unlink(path)
    return archive


def get_tddft_excitations(logfile):
    """
    Read a excitation energies after a TD-DFT calculation.

    Returns:

        A list: A list of tuple for each transition such as
                [(energie (eV), lambda (nm), oscillatory strength), ... ]
    """

    float_patt = re.compile(r"\s*([+-]?\d+\.\d+)")
    state_patt = re.compile(r"[a-zA-Z]*let")
    transitions = {"Singlet": [],
                   "Triplet": []
                   }

    # read in file
    with open(logfile, "r") as f:
        line = f.readline()
        td = False
        while line != "":
            if re.search(r"^\sExcitation energies and oscillator strengths:", line):
                td = True

            if td:
                if re.search(r"^\sExcited State\s*\d", line):
                    val = [float(v) for v in float_patt.findall(line)]
                    try:
                        state = state_patt.findall(line)[0]
                    except:
                        state_val = val.pop(0)
                        if state_val == 1:
                            state = "Singlet"
                        else:
                            state = "Triplet"
                    # transitions.append(tuple(val[0:3]))
                    transitions[state].append(tuple(val))
            line = f.readline()
    return transitions


def write_nto(tddft_log, excitation_num, tddft_chk=None):
    """
    Run NTO analysis after a TDDFT calculation. https://gaussian.com/faq4/
    :param tddft_log: str, path to TDDFT calculation log file
    :param excitation_num: int, number for excitation on which to run the NTO analysis
    :param tddft_chk: str, path to TDDFT calculation checkpoint file (assumed to be the same name as log if not specified)

    """
    tddft_chk = tddft_chk or tddft_log.split(".")[0] + ".chk"
    nto_com = "{}_state{:02d}.com".format(tddft_log.split(".")[0], excitation_num)
    nto_chk = "{}.chk".format(nto_com.split(".")[0])

    gout = GaussianOutput(tddft_log)
    ginp = gout.to_input()
    ginp.route_parameters = ginp.route_parameters or {}
    if ginp.route_parameters.get("iop(3107", ):
        iop_str = ginp.route_parameters["iop(3107"].split(",")[0]
        ginp.route_parameters = {"iop(3/107={}, 3/108={})".format(iop_str, iop_str): ""}
    ginp.route_parameters.update({"Geom": "AllCheck", "Guess": "(Read,Only)", "Density": "(Check,Transition={})".format(excitation_num),
                                  "Pop": "(Minimal,NTO,SaveNTO)"})
    ginp.link0_parameters.update({"%chk": nto_chk, "%oldchk": tddft_chk})
    ginp.write_file(nto_com, cart_coords=True)
    return nto_com, nto_chk

def resolve_charge_multiplicity(task, paramset, fw_spec, gs_charge, gs_spin):
    """Resolve an absolute charge and configured multiplicity without mutating parameters.

    ``charge`` is a relative charge from the neutral ground-state charge. Explicit
    ``fw_spec`` and task values override the parameter set. The parity-derived
    multiplicity is diagnostic only when a multiplicity has been configured.
    """
    relative_charge = spec_or_task(
        task, fw_spec, "charge", _parameter_value(paramset, "charge", 0)
    )
    configured_multiplicity = spec_or_task(
        task, fw_spec, "multiplicity", _parameter_value(paramset, "multiplicity")
    )
    try:
        relative_charge = int(relative_charge)
        gs_charge = int(gs_charge)
        gs_spin = int(gs_spin)
    except (TypeError, ValueError) as exc:
        raise ValueError("Ground-state charge, spin, and relative charge must be integers") from exc

    if gs_spin < 1:
        raise ValueError("Ground-state spin multiplicity must be a positive integer")
    automatic_multiplicity = (gs_spin - 1 - relative_charge) % 2 + 1
    if configured_multiplicity is None:
        multiplicity = automatic_multiplicity
    else:
        try:
            multiplicity = int(configured_multiplicity)
        except (TypeError, ValueError) as exc:
            raise ValueError("Configured spin multiplicity must be a positive integer") from exc
        if multiplicity < 1:
            raise ValueError("Configured spin multiplicity must be a positive integer")
    if (multiplicity - 1) % 2 != (gs_spin - 1 - relative_charge) % 2:
        raise ValueError(
            "Multiplicity {} is incompatible with the electron-count parity for "
            "relative charge {}".format(multiplicity, relative_charge)
        )
    if configured_multiplicity is not None and multiplicity != automatic_multiplicity:
        warnings.warn(
            "Configured multiplicity {} differs from the parity-derived value {} "
            "for relative charge {}; preserving the configured value.".format(
                multiplicity, automatic_multiplicity, relative_charge
            ),
            RuntimeWarning,
            stacklevel=2,
        )
    return gs_charge + relative_charge, multiplicity


def geometry_key_candidates(task, fw_spec, geometry):
    """Return name-tagged and exact geometry keys, preferring tagged producer output."""
    if not geometry:
        return []
    name_tag = fw_spec.get("name_tag") or task.get("name_tag") or ""
    if name_tag and not geometry.startswith(name_tag):
        return [name_tag + geometry, geometry]
    return [geometry]


class ElectronicStructureTaskMixin:
    """Shared storage, hashing, cache, run-log, and FWAction helpers for DFT FireTasks.

    Engine classes provide ``conditions_function`` and ``hash_function`` when
    their records must use engine-specific conditions. The defaults preserve
    the existing Gaussian schema.
    """

    conditions_function = staticmethod(orig_conditions)
    hash_function = staticmethod(orig_hash_id)
    result_data_store = None

    def local_conditions(self):
        functional = getattr(self, "record_functional", None)
        if functional is None:
            functional = getattr(self, "functional", None)
        if functional is None and hasattr(self, "paramset"):
            functional = _parameter_value(self.paramset, "functional")
        basis = getattr(self, "record_basis", None)
        if basis is None:
            basis = getattr(self, "basis", None)
        if basis is None and hasattr(self, "paramset"):
            basis = _parameter_value(self.paramset, "basis_set")
        tuning = getattr(self, "result_iop_str", getattr(self, "iop_str", None))
        return self.conditions_function(functional, basis, tuning_parameter=tuning, solvent=getattr(self, "solvent", None))

    def local_key(self, calc_name=None):
        conditions = self.local_conditions()
        return self.hash_function(
            self.identifier, calc_name or self.calc_name,
            conditions["functional"], conditions["basis_set"],
            tuning_parameter=getattr(self, "result_iop_str", getattr(self, "iop_str", None)),
            solvent=getattr(self, "solvent", None),
        )

    def existing_data(self, _hash=None, calc_name=None):
        data_store = self.result_data_store or self.data_store
        key = _hash or self.local_key(calc_name)
        return get_existing_data(key, data_store=data_store, store_dir=self.store_dir)

    def append_runfile_log(self, data_hash):
        if not getattr(self, "runfile_log", None):
            return
        with open(self.runfile_log, "a", encoding="utf-8") as handle:
            handle.write("{}, {}\n".format(data_hash, self.working_dir))

    def common_update_spec(self, run_dir=None, **extra):
        update = {
            "identifier": self.identifier,
            "gs_charge": self.gs_charge,
            "gs_spin": self.gs_spin,
            "iop_str": getattr(self, "iop_str", None),
            "data_store": self.data_store,
        }

        if getattr(self, "smiles", None):
            update["smiles"] = self.smiles

        update.update(extra)
        return update


def _parameter_value(paramset, name, default=None):
    if isinstance(paramset, dict):
        return paramset.get(name, default)
    return getattr(paramset, name, default)
